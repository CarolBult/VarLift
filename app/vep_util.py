import yaml
import logging
import requests
import numpy as np
import pandas as pd
import subprocess
import json
import os
import platform
import shutil
import tempfile
import threading
from pathlib import Path

from app.variant_scoring import add_intron_offsets, scoring_class, CODING, SPLICE


# Load Config
with open('app/config.yaml') as f:
    config = yaml.safe_load(f)

# Load APIs
ensembl_base_url = config['api']['ensembl_base_url']
interpro_base_url = config['api']['interpro_base_url']

# Load VEP paths
apptainer_main = config['paths']['apptainer_main']
vep_output_file = config['paths']['vep_output']
vep_input_file = config['paths']['vep_input']

# Folder holding ensembl-vep.sif, vep_cache and processing (app/vep)
vep_dir = Path(vep_input_file).parent.parent.resolve()

# Number of VEP worker processes (--fork); None runs VEP in one process.
# The batch runner sets this, the web app leaves it unset.
vep_forks = None

# Pfam domain names saved from earlier InterPro requests
pfam_names_file = config['paths']['pfam_names']
_pfam_names = None
_pfam_lock = threading.Lock()


def _save_pfam_name(pfam_domain_id, long_name):
    '''
    Add a domain name to the saved InterPro names, writing the file atomically.
    '''
    with _pfam_lock:
        _pfam_names[pfam_domain_id] = long_name
        Path(pfam_names_file).parent.mkdir(parents=True, exist_ok=True)
        tmp_file = f'{pfam_names_file}.tmp'
        with open(tmp_file, 'w') as f:
            json.dump(_pfam_names, f, indent=4, sort_keys=True)
        os.replace(tmp_file, pfam_names_file)


def get_domain_name(pfam_domain_id):
    '''
    Get a Pfam domain name, from saved names if present, otherwise from InterPro.

    Parameters:
        pfam_domain_id: string. Pfam domain ID to extract full name for.

    Returns:
        string. The corresponding long name for given domain ID.
    '''
    global _pfam_names

    # Use a saved name when we have one
    with _pfam_lock:
        if _pfam_names is None:
            try:
                with open(pfam_names_file) as f:
                    _pfam_names = json.load(f)
            except (FileNotFoundError, json.JSONDecodeError):
                _pfam_names = {}
        if pfam_domain_id in _pfam_names:
            return _pfam_names[pfam_domain_id]

    # Construct URL
    url = interpro_base_url + pfam_domain_id
    headers = {'Accept': 'application/json'}

    # Log InterPro request
    logging.info(f'InterPro Request: {url}')

    try:
        # Make request to InterPro REST API
        r = requests.get(url, headers=headers, timeout=10)
        r.raise_for_status()
        data = r.json()

        # Extract domain long name
        metadata = data['metadata']
        long_name = metadata['name'].get('name') or metadata['name'].get('value')

        # Save for later searches; failures are not saved so they are retried
        if long_name:
            _save_pfam_name(pfam_domain_id, long_name)

        # Return domain long name
        return long_name
    
    # Return None if the request fails
    except Exception:
        logging.error(f'InterPro Request Failed: {url}')
        return None


def extract_pfam_name(domain_list):
    '''
    Extract first Pfam domain name from a VEP domains list.
    
    Parameters:
        domain_list: list of dicts. Output from VEP.
    
    Returns:
        str. Pfam domain ID or None.
    '''
    if not isinstance(domain_list, list):
        return None
    for d in domain_list:
        if isinstance(d, dict) and d.get('db') == 'Pfam':
            return d.get('name')
    return None


def vep_input(variants, input_path):
    '''
    Creates a VCFv4.0 of unique variants in given DataFrame.

    Parameters:
        variants: DataFrame. Contains Chromosome, Start, Ref, Alt
        input_path: Path. VCF file to create.
    '''
    unique_variants = variants.drop_duplicates(subset='Submission')

    with open(input_path, 'w') as f:
        # VCF meta-information
        f.write('##fileformat=VCFv4.0\n')

        # Header line
        f.write('#CHROM\tPOS\tID\tREF\tALT\n')

        # Write variants
        for _, row in unique_variants.iterrows():
            f.write(f'{row['Submission']}\n')
            

def apptainer_vep(species, query=True, input_file='input.vcf', output_file='output.json', coding_only=True,
                  pick_order=None):
    '''
    Runs local VEP on input file for species.

    Parameters:
        species: str. Either 'homo_sapiens' or 'mus_musculus'.
        input_file: str. Input file, relative to the processing directory. Defaults to 'input.vcf'
        output_file: str. Output file, relative to the processing directory. Defaults to 'output.json'
        coding_only: bool. Only report consequences in coding sequence. Defaults to True.
        pick_order: str. VEP --pick_order for human runs. Defaults to MANE Select, then length.
    '''

    # macOS runs Apptainer inside the Lima VM, where app/vep is already mounted at /main.
    # Linux and Windows (WSL) run Apptainer directly, binding app/vep to /main; the
    # image path is read before the bind applies, so it must be the host path.
    if platform.system() == 'Darwin':
        cmd = ['limactl', 'shell', 'apptainer', '--',
               'apptainer', 'exec',
               '--bind', '/main:/main',
               '/main/ensembl-vep.sif']
    else:
        cmd = ['apptainer', 'exec',
               '--bind', f'{vep_dir}:/main',
               f'{vep_dir}/ensembl-vep.sif']

    cmd += ['vep',
            '--dir_cache', '/main/vep_cache',
            '--input_file', f'/main/processing/{input_file}',
            '--output_file', f'/main/processing/{output_file}',
            '--json',
            '--cache',
            '--offline',
            '--force_overwrite',
            '--species', species,
            '--domains',
            '--biotype',
            '--symbol',
            '--numbers']

    if coding_only:
        cmd += ['--coding_only']

    if vep_forks:
        cmd += ['--fork', str(vep_forks)]
    
    # SIFT predictions are in both caches; Ensembl computes PolyPhen-2 for human proteins only.
    # Mouse alleles (not the query) don't show either, so their runs skip them
    if species == 'homo_sapiens' or query:
        cmd += ['--sift', 'b']

    if species == 'homo_sapiens':
        # --mane reports each transcript's MANE Select / MANE Plus Clinical status
        cmd += ['--polyphen', 'b', '--mane',
                '--pick', '--pick_order',
                pick_order or 'mane_select,length']
    
    if species == 'mus_musculus' and query:
        cmd += ['--pick',
                '--pick_order', 'canonical,length']

    # VEP's error output is kept so a failure can be logged with its cause
    subprocess.run(cmd, check=True, stderr=subprocess.PIPE, text=True)


def parse_vep_json(input_file=vep_output_file, keep_intergenic=False):
    '''
    Parse VEP json output (Docker output) into a DataFrame.

    Parameters:
        inpute_file. str. path to json for parsing.
        keep_intergenic: bool. Keep variants with no transcript consequences as a row
            holding only their most severe consequence. Defaults to False.
    
    Returns:
        DataFrame. VEP Output.
    '''

    all_dfs = []

    with open(input_file) as f:
        for line in f:
            if not line.strip():
                continue

            variant = json.loads(line)

            consequences = variant.get('transcript_consequences', [])
            if not consequences and keep_intergenic:
                all_dfs.append(pd.DataFrame([{'consequence_terms': [variant.get('most_severe_consequence')],
                                              'Submission': variant.get('input')}]))
                continue

            if not consequences:
                logging.warning(f"No transcript consequences for {variant.get('input')}")
                continue

            # Flatten transcript consequences
            df = pd.json_normalize(consequences)

            # Keep only columns you care about
            keep = ['gene_symbol', 'transcript_id',
                    'polyphen_prediction', 'polyphen_score',
                    'sift_prediction', 'sift_score',
                    'amino_acids', 'protein_start',
                    'consequence_terms', 'exon', 'intron',
                    'domains', 'codons',
                    'impact', 'biotype',
                    'hgvsp', 'hgvsc', 'mane_plus_clinical']
            df = df[[c for c in keep if c in df.columns]]

            # Extract Pfam domain
            if 'domains' in df.columns:
                df['Domain'] = df['domains'].apply(extract_pfam_name)
                df.drop(columns=['domains'], inplace=True)
            else:
                df['Domain'] = None

            # Attach submitted input (optional)
            df['Submission'] = variant.get('input')

            all_dfs.append(df)

    vep_df = pd.concat(all_dfs, ignore_index=True) if all_dfs else pd.DataFrame()
    vep_df = vep_df.replace({np.nan: None})

    return vep_df


def prepare_vep_output(vep_df):
    '''
    Cleans VEP output for desired protein information and format.

    Parameters:
        vep_df: DataFrame. Vep output from fetch_vep_data function.
    
    Returns:
        DataFrame. Containing Transcript ID, Gene Symbol, HGVS, Biotype, Exon Rank, Pfam Domain ID, Pfam Domain Name, Polyphen Prediction
        Polyphen Score, SIFT Prediction, SIFT Score (when VEP reports them), Molecular Consequence, Sequence Change, Amino Acids, refAA, varAA.
    '''
    # Splice-site and intronic variants have no protein fields, and scoring compares
    # intron fields for every variant, so these are always present
    for col in ['protein_start', 'amino_acids', 'codons', 'exon', 'intron', 'intron_offset', 'Domain']:
        if col not in vep_df.columns:
            vep_df[col] = None

    # Split amino_acids to REFAA and VARAA if in X/Y format
    vep_df['protein_start'] = vep_df['protein_start'].astype('Int64')


    # Extract ref/varAA
    aa = vep_df['amino_acids'].astype('string').str.strip().str.extract(r"^(?P<refAA>[A-Z\*])(?:/(?P<varAA>[A-Z\*]))?$")

    vep_df['refAA'] = aa['refAA']
    vep_df['varAA'] = aa['varAA']

    # Handle synoymous variants (non-coding rows have no amino acids at all)
    vep_df["varAA"] = vep_df["varAA"].where(vep_df["refAA"].isna(), vep_df["varAA"].fillna("="))


    # Build the change string
    ref_str = vep_df['refAA'].astype('string')
    pos_str = vep_df['protein_start'].astype('string')
    var_str = vep_df['varAA'].astype('string')

    # Frameshifts and multi-residue indels (e.g. RE/X, -/X) keep VEP's residues around
    # the position (RE1812X), so their position can still be compared
    multi = vep_df['amino_acids'].astype('string').str.strip().str.extract(r"^(?P<ref>[A-Z\*\-]+)/(?P<var>[A-Z\*\-]+)$")
    multi_str = multi['ref'].str.cat(pos_str).str.cat(multi['var'])

    vep_df['amino_acids'] = ref_str.str.cat(pos_str).str.cat(var_str).fillna(multi_str)


    # Merge consequence terms into a single string
    vep_df['consequence_terms'] = vep_df['consequence_terms'].apply(lambda x: ','.join(x) if isinstance(x, list) else x)


    # # Fetch domain names
    # Fetch Pfam domain names from InterPro (one API call per unique domain)
    if 'Domain' in vep_df.columns:
        unique_domains = [d for d in vep_df['Domain'].unique() if pd.notna(d)]
        name_map = {d: get_domain_name(d) for d in unique_domains}
        vep_df['domain_name'] = vep_df['Domain'].map(name_map)
    # for domain in vep_df['Domain'].unique():
    #     if domain == None:
    #         dom_name = None
    #     else:
    #         dom_name = get_domain_name(domain)
    #     vep_df.loc[vep_df['Domain'] == domain, 'domain_name'] = dom_name

    
    # Create protein DataFrame
#    keep = ['Name', 'Submission', 'gene_symbol', 'transcript_id', 'HGVS', 'biotype', 'exon', 'Domain', 'polyphen_prediction', 
#           'polyphen_score', 'consequence_terms', 'codons', 'amino_acids', 'refAA', 'protein_start', 'varAA']
    keep = ['Name', 'Submission', 'gene_symbol', 'transcript_id', 'HGVS', 'biotype', 'exon', 'intron', 'intron_offset', 'Domain', 'domain_name', 'polyphen_prediction',
            'polyphen_score', 'sift_prediction', 'sift_score', 'consequence_terms', 'codons', 'amino_acids', 'refAA', 'protein_start', 'varAA']
    cols_present = [col for col in keep if col in vep_df.columns]
    protein_df = vep_df[cols_present].copy()

    # Update column names
    protein_df.rename(columns={'transcript_id': 'Transcript ID', 'gene_symbol': 'Gene Symbol', 'biotype': 'Biotype',
                       'exon': 'Exon Rank', 'intron': 'Intron Rank', 'intron_offset': 'Intron Offset',
                       'Domain': 'Pfam Domain ID', 'domain_name': 'Pfam Domain Name',
                       'polyphen_prediction': 'Polyphen Prediction', 'polyphen_score': 'Polyphen Score',
                       'sift_prediction': 'SIFT Prediction', 'sift_score': 'SIFT Score',
                       'consequence_terms': 'Molecular Consequence', 'codons': 'Sequence Change', 'amino_acids': 'Amino Acids'},
                       inplace=True,  errors='ignore')

#    protein_df.rename(columns={'transcript_id': 'Transcript ID', 'gene_symbol': 'Gene Symbol', 'biotype': 'Biotype', 
#                       'exon': 'Exon Rank', 'Domain': 'Pfam Domain ID', 
#                       'polyphen_prediction': 'Polyphen Prediction', 'polyphen_score': 'Polyphen Score', 
#                       'consequence_terms': 'Molecular Consequence', 'codons': 'Sequence Change', 'amino_acids': 'Amino Acids'}, 
#                       inplace=True,  errors='ignore')
    
    return protein_df


def run_vep(variants, species, query=True, coding_only=True, pick_order=None):
    '''
    Runs VEP using help functions.

    Parameters:
        variants: DataFrame. Contains Chromosome, Start, Ref, Alt
        species: str. Either 'homo_sapiens' or 'mus_musculus'.
        coding_only: bool. Only report consequences in coding sequence; when False,
            variants outside any transcript are kept too. Defaults to True.
    
    Returns:
        DataFrame. VEP Output.
    '''
    # Each run gets its own folder so simultaneous searches can't overwrite each other's files
    processing_dir = Path(vep_input_file).parent
    processing_dir.mkdir(parents=True, exist_ok=True)
    run_dir = Path(tempfile.mkdtemp(dir=processing_dir))

    try:
        vep_input(variants, run_dir / 'input.vcf')

        try:
            apptainer_vep(species, query=query,
                          input_file=f'{run_dir.name}/input.vcf', output_file=f'{run_dir.name}/output.json',
                          coding_only=coding_only, pick_order=pick_order)

            vep_df = parse_vep_json(run_dir / 'output.json', keep_intergenic=not coding_only)
            vep_df = add_intron_offsets(vep_df, species)

        except Exception as error:
            # The search goes on with no VEP results, so log why: VEP's own error output, or
            # the exception (e.g. apptainer not installed, or the image or cache not found)
            if isinstance(error, subprocess.CalledProcessError):
                stderr = (error.stderr or '').strip()
                logging.error(f'VEP failed for {species} (exit code {error.returncode}): '
                              f'{stderr[-2000:] or "no error output"}')
            else:
                logging.exception(f'VEP request failed for {species}')
            vep_df = pd.DataFrame(columns=['gene_symbol','transcript_id','amino_acids','protein_start',
                                           'consequence_terms','exon','codons','impact','biotype',
                                           'Domain','Submission','Name'])

    finally:
        shutil.rmtree(run_dir, ignore_errors=True)

    return vep_df


def run_vep_scorable(variants, species, query=True):
    '''
    Runs VEP for the variants VarLift can score: those with a coding, splice-site or
    intronic consequence.

    Human variants and submitted mouse variants are annotated on one transcript each:
    MANE Select (human) or the canonical transcript (mouse), whatever the consequence
    there, so a splice-site variant isn't moved to a minor transcript where the same base
    happens to be coding. A human variant that is not coding on MANE Select but is coding
    on the MANE Plus Clinical transcript (e.g. MECP2 e2-only exon 1) is annotated there.

    Mouse alleles (query=False) are annotated on every transcript: coding consequences
    first, then splice-site and intronic ones for alleles with no coding consequence.

    Parameters:
        variants: DataFrame. Contains Chromosome, Start, Ref, Alt and Submission.
        species: str. Either 'homo_sapiens' or 'mus_musculus'.

    Returns:
        tuple. DataFrame of scorable VEP rows, and DataFrame of VEP rows for the variants
        that can't be scored (or None when there were none).
    '''
    is_scorable = lambda df: df['consequence_terms'].apply(scoring_class).isin([CODING, SPLICE])

    if species == 'homo_sapiens' or query:
        vep_df = run_vep(variants, species, query=query, coding_only=False)
        if vep_df.empty or 'consequence_terms' not in vep_df.columns:
            return vep_df.iloc[0:0], vep_df

        if species == 'homo_sapiens':
            not_coding = vep_df.loc[vep_df['consequence_terms'].apply(scoring_class) != CODING, 'Submission']
            rest = variants[variants['Submission'].isin(set(not_coding))]
            if not rest.empty:
                mpc = run_vep(rest, species, query=query, coding_only=True,
                              pick_order='mane_plus_clinical,mane_select,length')
                if not mpc.empty and 'mane_plus_clinical' in mpc.columns:
                    mpc = mpc[mpc['mane_plus_clinical'].notna()]
                    vep_df = pd.concat([vep_df[~vep_df['Submission'].isin(set(mpc['Submission']))], mpc],
                                       ignore_index=True)

        scorable = is_scorable(vep_df)
        noncoding_df = vep_df[~scorable]
        return vep_df[scorable].reset_index(drop=True), (noncoding_df if not noncoding_df.empty else None)

    vep_df = run_vep(variants, species, query=query)

    rest = variants[~variants['Submission'].isin(set(vep_df.get('Submission', [])))]
    if rest.empty:
        return vep_df, None

    noncoding_df = run_vep(rest, species, query=query, coding_only=False)
    if noncoding_df.empty or 'consequence_terms' not in noncoding_df.columns:
        return vep_df, noncoding_df

    splice_df = noncoding_df[noncoding_df['consequence_terms'].apply(scoring_class) == SPLICE]
    if not splice_df.empty:
        vep_df = pd.concat([vep_df, splice_df], ignore_index=True)

    return vep_df, noncoding_df
