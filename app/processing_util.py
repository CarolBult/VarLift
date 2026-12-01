import re
import pandas as pd

from app.clinvar_summary import variants_for_genes
from app.variant_scoring import scoring_class, SPLICE, TRUNCATION_WINDOW, _coding_junctions, _intron_number, config
from app.protein_alignment import homologous_position, SequenceUnavailable
from app.gene_util import human_gene_pqt


# ClinVar records this long or longer (large deletions, copy-number changes) overlap every
# window, so they are left out of the positional candidates
LARGE_VARIANT_BP = 50

# The splice region at each end of an intron: exonic bases, and intronic bases (reaching
# further into the intron when the mouse variant is deeper)
SPLICE_REGION_EXONIC = 3
SPLICE_REGION_INTRONIC = 20


# One submitted line: chromosome:start-end:ref/alt, optionally followed by a tab (or
# spaces) and a label. A leading "chr" (as in UCSC and many VCFs) is accepted and dropped.
VARIANT_LINE = re.compile(r'^(?:chr)?((\w+):(\d+)-(\d+):([ACGTacgt]+)/([ACGTacgt]+))(?:\s+(.*))?$', re.IGNORECASE)


def unreadable_lines(input):
    '''Return the non-blank lines of a batch input that are not in the variant format.'''
    return [line.strip() for line in input.splitlines()
            if line.strip() and not VARIANT_LINE.match(line.strip())]


def process_batch_query(input):
    '''
    Processes a string resulting from the batch input of variants with formatting:
    chromosome:start-end:ref/allele, optionally followed by a tab (or spaces) and a label.
    The label is only displayed with the submitted variant; it is not used in the analysis.
    A "chr" prefix on the chromosome is removed, so chr2 and 2 are the same variant.
    Lines in any other format are skipped; unreadable_lines lists them.

    Parameters:
        input: string. Multiline string containg all variants to process.

    Returns: DataFrame. Containing Name, Chromosome, Start, Stop, Ref, Alt and Label for each variant.
    '''
    variants = []
    for line in input.splitlines():
        match = VARIANT_LINE.match(line.strip())
        if match:
            # The name is built without the prefix, so it matches ClinVar and the results tables
            chrom, ref, alt = match.group(2).upper(), match.group(5).upper(), match.group(6).upper()
            variants.append({'Name': f'{chrom}:{match.group(3)}-{match.group(4)}:{ref}/{alt}',
                             'Chromosome': chrom,
                             'Start': int(match.group(3)),
                             'Stop': int(match.group(4)),
                             'Ref': ref,
                             'Alt': alt,
                             'Label': (match.group(7) or '').strip()})

    return pd.DataFrame(variants)


def prepare_submission(variants):
    '''
    Converts a DataFrame of variants into a list of HGHVS notations for VEP querying
    
    Parameters:
        variants: DataFrame. containing Chromosome, Start, Ref, Alt.

    Returns:
        tuple. list of strings and dictionary. HGVS notations (chrom:g.startRef>Alt) and mapping of HGVS to names.
    '''

    variants['Submission'] = (variants['Chromosome'].astype(str) + '\t' + variants['Start'].astype(str) + '\t.\t' + variants['Ref'] + '\t' + variants['Alt'])

    # ClinVar records without VCF alleles have no Submission; several NaN keys would break .map()
    has_submission = variants['Submission'].notna()
    try: submission_HGVS_map = dict(zip(variants.loc[has_submission, 'Submission'], variants.loc[has_submission, 'Name']))

    except: submission_HGVS_map = None

    return variants, submission_HGVS_map


def _cds_intervals(exons, c_from, c_to):
    '''Genomic intervals covering coding bases c_from..c_to of one transcript (its exon rows).'''
    out = []
    for e in exons[exons['cds_start'].notna()].itertuples():
        lo, hi = max(c_from, e.cds_start), min(c_to, e.cds_end)
        if lo > hi:
            continue
        if e.strand == '+':
            out.append((e.start + (lo - e.cds_start), e.start + (hi - e.cds_start)))
        else:
            out.append((e.end - (hi - e.cds_start), e.end - (lo - e.cds_start)))
    return out


def _splice_intervals(exons, rank, offset):
    '''
    Genomic intervals of the splice region at both ends of intron `rank` (its exon rows).
    The region on the mouse variant's side reaches past the variant's own offset.
    '''
    g = exons.set_index('rank')
    if rank not in g.index or rank + 1 not in g.index:
        return []
    try:
        off = int(offset)
    except (TypeError, ValueError):
        off = 0
    donor_depth = max(SPLICE_REGION_INTRONIC, off + SPLICE_REGION_INTRONIC // 2)
    acceptor_depth = max(SPLICE_REGION_INTRONIC, -off + SPLICE_REGION_INTRONIC // 2)
    ex = SPLICE_REGION_EXONIC - 1
    before, after = g.loc[rank], g.loc[rank + 1]
    if before['strand'] == '+':
        return [(before['end'] - ex, before['end'] + donor_depth), (after['start'] - acceptor_depth, after['start'] + ex)]
    return [(before['start'] - donor_depth, before['start'] + ex), (after['end'] - ex, after['end'] + acceptor_depth)]


def _equivalent_intron(m_tx, m_rank, h_tx):
    '''
    The human intron equivalent to intron m_rank of mouse transcript m_tx: the one that splits
    the coding sequence at the aligned residue (within one) with the same codon phase, as in
    the Intron Match criterion. Introns outside the coding sequence fall back to their number.
    '''
    mj = (_coding_junctions([m_tx], 'mouse') or {}).get(m_tx, {}).get(m_rank)
    if mj is None:
        return m_rank
    hj = (_coding_junctions([h_tx], 'human') or {}).get(h_tx, {})
    try:
        aligned = homologous_position(m_tx, 'mouse', h_tx, 'human', (mj - 1) // 3 + 1)
    except SequenceUnavailable:
        return None
    if aligned is None:
        return None
    return next((r for r, j in hj.items() if j % 3 == mj % 3 and abs((j - 1) // 3 + 1 - aligned) <= 1), None)


def _positional_candidates(variant_summary, mouse_rows):
    '''
    ClinVar variants near the position equivalent to each mouse variant, on the human gene's
    canonical (MANE Select) transcript: for coding variants, within TRUNCATION_WINDOW residues
    of the aligned residue; for splice-site and intronic variants, in the splice region of the
    equivalent intron. Records of LARGE_VARIANT_BP or more are left out.
    '''
    small = variant_summary[(variant_summary['Stop'] - variant_summary['Start']) < LARGE_VARIANT_BP]
    canonical = dict(zip(human_gene_pqt['Name'], human_gene_pqt['canonical_transcript']))
    h_txs = [canonical[g] for g in mouse_rows['Hum_Gene'].unique() if pd.notna(canonical.get(g))]
    exons = pd.read_parquet(config['paths']['human_exon_pqt'], filters=[('transcript_id', 'in', h_txs)])
    exons = {t: g for t, g in exons.groupby('transcript_id')}

    found = []
    for row in mouse_rows.itertuples():
        h_tx = canonical.get(row.Hum_Gene)
        m_tx = getattr(row, 'Transcript_ID', None)
        if pd.isna(h_tx) or h_tx not in exons or pd.isna(m_tx):
            continue
        intervals = []
        if scoring_class(row.Molecular_Consequence) == SPLICE:
            m_rank = _intron_number(row.Intron_Rank)
            h_rank = _equivalent_intron(m_tx, m_rank, h_tx) if m_rank is not None else None
            if h_rank is not None:
                intervals = _splice_intervals(exons[h_tx], h_rank, row.Intron_Offset)
        elif pd.notna(row.protein_start):
            try:
                aligned = homologous_position(m_tx, 'mouse', h_tx, 'human', int(row.protein_start))
            except SequenceUnavailable:
                aligned = None
            if aligned is not None:
                intervals = _cds_intervals(exons[h_tx], (aligned - TRUNCATION_WINDOW - 1) * 3 + 1,
                                           (aligned + TRUNCATION_WINDOW) * 3)
        if not intervals:
            continue
        gene = small[small['GeneSymbol'] == row.Hum_Gene]
        hit = pd.Series(False, index=gene.index)
        for lo, hi in intervals:
            hit |= (gene['Start'] <= hi) & (gene['Stop'] >= lo)
        found.append(gene[hit].assign(**{'Hum Gene': row.Hum_Gene, 'Input Name': row.Input_Name}))

    return (pd.concat(found, ignore_index=True) if found
            else pd.DataFrame(columns=list(variant_summary.columns) + ['Hum Gene', 'Input Name']))


def process_human_fetch(hum_gene_df, mouse_protein_df, gene_input_df):
    '''
    ClinVar candidates for each mouse variant in the human homolog:
      - variants with the same amino-acid change anywhere in the gene (coding), or SNVs the
        same distance into an intron (splice-site and intronic);
      - variants near the equivalent position (see _positional_candidates), whatever the change.
    'Candidate For' lists the submitted variants (Input Name) each candidate was chosen for.

    Returns:
        tuple. Candidate variants (with VCF-style Chromosome, Start, Stop, Ref, Alt for VEP and
        the ClinVar lookup) and their ClinVar phenotypes.
    '''
    merged_df = mouse_protein_df.merge(gene_input_df, left_on='Gene Symbol', right_on='Mus Gene')
    # The gene join pairs each mouse row with every variant in its gene; keep its own
    merged_df = merged_df[merged_df['Name'] == merged_df['Input Name']]

    # Only the homologous genes' rows can match the merge below
    variant_summary_grch38 = variants_for_genes(merged_df['Hum Gene'].unique().tolist())

    splice = merged_df['Molecular Consequence'].apply(scoring_class) == SPLICE

    # Coding variants match ClinVar variants with the same amino-acid change
    coding_matches = variant_summary_grch38.merge(
        merged_df.loc[~splice, ['Hum Gene', 'refAA', 'varAA', 'Input Name']].drop_duplicates(),
        left_on=['GeneSymbol', 'refAA', 'varAA'],
        right_on=['Hum Gene', 'refAA', 'varAA'],
        how='inner'
    )

    # Splice-site and intronic variants match ClinVar SNVs the same distance into an intron (c.123+5G>A)
    intron_offset = variant_summary_grch38['Name'].str.extract(r'c\.[-*]?\d+([+-]\d+)[ACGT]>[ACGT]', expand=False)
    intronic_matches = variant_summary_grch38.assign(**{'Intron Offset': intron_offset}).merge(
        merged_df.loc[splice, ['Hum Gene', 'Intron Offset', 'Input Name']].dropna().drop_duplicates(),
        left_on=['GeneSymbol', 'Intron Offset'],
        right_on=['Hum Gene', 'Intron Offset'],
        how='inner'
    ).drop(columns='Intron Offset')

    # Variants near the equivalent position, whatever the change (column names without
    # spaces, so the rows can be read as named tuples)
    positional = _positional_candidates(
        variant_summary_grch38, merged_df.rename(columns=lambda c: c.replace(' ', '_')))

    # One row per candidate, listing the submitted variants it was chosen for ('Candidate For'),
    # so each submitted variant is only scored against its own candidates
    homologous_variants = pd.concat([coding_matches, intronic_matches, positional], ignore_index=True)
    candidate_for = homologous_variants.groupby(['AlleleID', 'Hum Gene'])['Input Name'].agg(lambda s: sorted(set(s)))
    homologous_variants = (homologous_variants.drop(columns='Input Name')
                           .drop_duplicates(subset=['AlleleID', 'Hum Gene'])
                           .merge(candidate_for.rename('Candidate For').reset_index(), on=['AlleleID', 'Hum Gene']))

    homologous_variants = homologous_variants.merge(
        hum_gene_df[['Gene Symbol']],
        left_on=['GeneSymbol'],
        right_on=['Gene Symbol'],
        how='inner'
    )

    # VCF-style position and alleles (forward strand, indels with their anchor base), as VEP and
    # the ClinVar VCF lookup expect; records without them can't be annotated
    vcf_ok = ((homologous_variants['PositionVCF'] > 0)
              & homologous_variants['ReferenceAlleleVCF'].astype(str).str.fullmatch('[ACGTN]+')
              & homologous_variants['AlternateAlleleVCF'].astype(str).str.fullmatch('[ACGTN]+'))
    homologous_variants = homologous_variants[vcf_ok].copy()
    homologous_variants['Start'] = homologous_variants['PositionVCF'].astype(int)
    homologous_variants['Ref'] = homologous_variants['ReferenceAlleleVCF']
    homologous_variants['Alt'] = homologous_variants['AlternateAlleleVCF']
    homologous_variants['Stop'] = homologous_variants['Start'] + homologous_variants['Ref'].str.len() - 1
    homologous_variants = homologous_variants.drop(columns=['ReferenceAllele', 'AlternateAllele', 'PositionVCF',
                                                            'ReferenceAlleleVCF', 'AlternateAlleleVCF'])
    homologous_variants = homologous_variants.reset_index(drop=True)


    # Extract phenotypes
    phenotype_df = homologous_variants[['Name', 'PhenotypeIDS', 'PhenotypeList']].copy()
    phenotype_df['PhenotypeIDS'] = phenotype_df['PhenotypeIDS'].str.split('|')
    phenotype_df['PhenotypeList'] = phenotype_df['PhenotypeList'].str.split('|')

    phenotype_df = phenotype_df.explode(['PhenotypeIDS', 'PhenotypeList'], ignore_index=True)
    phenotype_df['HP_ID'] = phenotype_df['PhenotypeIDS'].str.extract(r'(HP:\d+)', expand=False)
    phenotype_df = phenotype_df.dropna(subset=['HP_ID'])
    phenotype_df['Phenotypes'] = phenotype_df['HP_ID'] + ',' + phenotype_df['PhenotypeList']


    phenotype_df = (
        phenotype_df
        .groupby('Name', sort=False)['Phenotypes']
        .apply(list)
        .reset_index()
    )

    return homologous_variants, phenotype_df

# Kinds of ClinVar variant, in the order the summary lists them
CLINVAR_KINDS = ['stop gained or frameshift', 'missense', 'in-frame insertion or deletion', 'synonymous',
                 'splice site or intronic', 'UTR', 'other', f'large ({LARGE_VARIANT_BP} bp or more)']


def clinvar_kind(name, length):
    '''
    The kind of a ClinVar variant, read from its name (HGVS on ClinVar's chosen transcript),
    e.g. 'NM_004992.4(MECP2):c.916C>T (p.Arg306Cys)' is missense. Used only to summarize
    the variants that were not evaluated; VEP annotates the evaluated ones.
    '''
    if pd.notna(length) and length >= LARGE_VARIANT_BP:
        return f'large ({LARGE_VARIANT_BP} bp or more)'
    name = name if isinstance(name, str) else ''
    protein = re.search(r'\(p\.([^)]*)\)', name)
    if protein:
        p = protein.group(1)
        if 'fs' in p or (p.endswith('Ter') and not p.startswith('Ter')):
            return 'stop gained or frameshift'
        if p.endswith('=') or p == '=':
            return 'synonymous'
        if re.fullmatch(r'[A-Z][a-z]{2}\d+[A-Z][a-z]{2}', p):
            return 'missense'
        if re.search(r'del|ins|dup', p):
            return 'in-frame insertion or deletion'
        return 'other'
    cdna = re.search(r':c\.(\S+)', name)
    if cdna:
        c = cdna.group(1)
        if re.match(r'[-*]?\d+[+-]\d+', c):
            return 'splice site or intronic'
        if c[0] in '-*':
            return 'UTR'
    return 'other'


def clinvar_coverage(hum_protein_df, gene_input_df):
    '''
    For each submitted mouse variant: how many ClinVar variants its human homolog has
    (GRCh38), how many were evaluated as candidates (shown in Human Variants Evaluated),
    and the rest by kind (clinvar_kind).

    Returns:
        list of dicts with Input Name, Gene, Total, Evaluated and Not Evaluated
        ({kind: count}, in CLINVAR_KINDS order, kinds with no variants left out).
    '''
    pairs = gene_input_df[['Input Name', 'Hum Gene']].dropna().drop_duplicates()
    if pairs.empty:
        return []
    clinvar = variants_for_genes(pairs['Hum Gene'].unique().tolist())
    clinvar = clinvar.assign(Kind=[clinvar_kind(n, l) for n, l in
                                   zip(clinvar['Name'], pd.to_numeric(clinvar['Stop'], errors='coerce')
                                       - pd.to_numeric(clinvar['Start'], errors='coerce'))])

    evaluated = {}
    if not hum_protein_df.empty and 'Candidate For' in hum_protein_df.columns:
        for name, inputs in zip(hum_protein_df['Name'], hum_protein_df['Candidate For']):
            for i in inputs if isinstance(inputs, list) else []:
                evaluated.setdefault(i, set()).add(name)

    out = []
    for input_name, gene in pairs.itertuples(index=False):
        rows = clinvar[clinvar['GeneSymbol'] == gene]
        done = evaluated.get(input_name, set())
        rest = rows.loc[~rows['Name'].isin(done), 'Kind'].value_counts()
        out.append({'Input Name': input_name, 'Gene': gene, 'Total': len(rows),
                    'Evaluated': int(rows['Name'].isin(done).sum()),
                    'Not Evaluated': {k: int(rest[k]) for k in CLINVAR_KINDS if rest.get(k, 0)}})
    return out
