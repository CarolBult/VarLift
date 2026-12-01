# VarLift User Guide

VarLift asks one question about a genetic variant: **is there an equivalent variant in the other species, and how closely does it match?**

Submit a human variant and VarLift finds the mouse alleles in the orthologous gene, scores how closely each one matches your variant at the sequence level, and scores how well each mouse model's phenotypes reproduce the human disease. Submit a mouse variant and VarLift finds human ClinVar variants at and around the equivalent position in the orthologous human gene, and the same change elsewhere in it, scores how closely each one matches, and scores how well the mouse gene's known phenotypes, pooled across all its alleles, match the human gene's.

This guide explains how to submit variants, how each part of the results page is built, how the scores are calculated, and where the underlying data come from.

**Contents**

1. [Submitting variants](#1-submitting-variants)
2. [How a variant is analyzed](#2-how-a-variant-is-analyzed)
3. [Reading the results](#3-reading-the-results)
4. [How variant equivalence is scored](#4-how-variant-equivalence-is-scored)
5. [How phenotype similarity is scored](#5-how-phenotype-similarity-is-scored)
6. [Data sources and versions](#6-data-sources-and-versions)
7. [How often the data are updated](#7-how-often-the-data-are-updated)
8. [Limitations](#8-limitations)
9. [Glossary](#9-glossary)

---

## 1. Submitting variants

![The Submit Variants panel](images/01-submit.png)

1. **Examples.** Click an example to place it in the box. The organism menu switches to match it. ACVR1 R206H (the classic fibrodysplasia ossificans progressiva variant) is a good first query.
2. **Variant box.** Enter one variant per line as `chromosome:start-end:ref/alt`, for example `2:157774114-157774114:C/T`. Use 1-based genomic coordinates on the forward strand of the assembly chosen in the Organism menu (GRCh38 for human, GRCm39 for mouse). A `chr` prefix is accepted and removed, so `chr2` and `2` are the same. Write insertions and deletions as in a VCF file, including the base before the change: `X:73079594-73079595:AG/A` deletes the G at mouse X:73079595. If any line is not in this format, VarLift does not run and lists the lines it could not read. To label a variant, add a tab (or spaces) and the label after it, for example `X:73079562-73079562:G/A<tab>Mecp2<tm5.1Bird>`. The label is shown beside the variant in the Variant Inputs list and as the first field of the Submitted Variant table; it is not used in the analysis. Variants entered more than once with different labels show all their labels, separated by semicolons.
3. **Organism.** Choose **Human (GRCh38)** or **Mouse (GRCm39)**. Coordinates must be on that assembly. VarLift does not convert GRCh37 or GRCm38 coordinates.
4. **Submit.** Starts the analysis. **Clear** empties the variant box; results already on screen stay until the next submission.
5. **Download All Results.** Saves every table for every submitted variant as one JSON file, together with the organism and the variants as entered. The file is named by when the results were produced, for example `VarLift_results_2026-11-13_0915.json`.
6. **Load Results.** Reopens a file saved with Download All Results, so you can browse it exactly as when it ran. The organism and the variant box are set back to what was submitted. To keep one set of results while running another, download it first and load it again later, or run the new set in a second browser tab.

While the query runs, a status panel shows **Assessing Variants…** and the elapsed time:

![Status panel while a query runs](images/02-assessing.png)

A single variant usually takes under a minute. Genes with many mouse alleles or ClinVar variants take longer. When the query finishes, the panel lists your variants. Click a variant to see its results. Variants with no coding, splice-site or intronic consequence, such as UTR or intergenic variants, are listed under **Not Evaluated**. Clicking one shows what VEP reports and why it was not compared. For a mouse variant, it also shows any MGI alleles at that position.

![Results ready panel](images/03-results-ready.png)

---

## 2. How a variant is analyzed

![VarLift pipeline overview](images/pipeline-overview.svg)

The figure shows both directions. The comparison variants differ (mouse alleles for a human query, candidate ClinVar variants for a mouse query), but every pair is scored the same way for variant equivalence. Phenotype similarity is scored per mouse allele for a human query, and once per gene for a mouse query. The tables below give the steps in detail.

### Human variant submitted

| Step | What VarLift does | Data used |
|---|---|---|
| 1. Annotate | Ensembl VEP annotates the variant on the MANE Select transcript (the longest transcript when there is none), whatever the consequence there. A variant that is not coding on MANE Select but is coding on the MANE Plus Clinical transcript is annotated on MANE Plus Clinical instead; for example, variants in MECP2 exon 1 that change only the e2 isoform. VEP reports the consequence, exon or intron number, Pfam domain, amino-acid change, and PolyPhen and SIFT predictions. | Ensembl VEP 116, GRCh38 cache |
| 2. Check that it can be scored | Coding, splice-site and intronic variants continue. UTR, non-coding-transcript and intergenic variants are reported as **not evaluated**, with the reason. | Sequence Ontology consequence terms |
| 3. Find the diseases | VarLift finds the variant's ClinVar records (exact position, reference and alternate allele) and converts their conditions to MONDO disease IDs. | ClinVar VCF and variant_summary, MONDO |
| 4. Collect human phenotypes | The variant's HPO terms are the HPO annotations of the diseases found in step 3, plus any HPO terms ClinVar cites for the variant itself. The gene's HPO terms come from HPO's gene-to-phenotype file. | ClinVar, HPO annotations |
| 5. Find the mouse ortholog | VarLift looks up the human gene in MGI's human–mouse homology report. | MGI HOM_ProteinCoding.rpt |
| 6. Find the mouse alleles | VarLift collects every MGI allele of the mouse gene that has genomic coordinates, and annotates each one on every mouse transcript with VEP. | Alliance variant–allele file (MGI data), VEP GRCm39 cache |
| 7. Add mouse diseases and phenotypes | Each allele gets the diseases it models (Disease Ontology terms converted to MONDO) and its MGI phenotype (MP) annotations. | MGI disease-model and phenotype reports |
| 8. Score | Every allele/transcript pair is scored for **variant equivalence** (Section 4). Every allele is scored for **phenotype similarity** (Section 5). | — |

### Mouse variant submitted

| Step | What VarLift does | Data used |
|---|---|---|
| 1. Annotate | VEP annotates the variant on the canonical mouse transcript (GRCm39), whatever the consequence there. VEP reports the same fields as for a human variant, except PolyPhen: Ensembl computes PolyPhen predictions for human proteins only, so a mouse variant has a SIFT prediction only. | Ensembl VEP 116, GRCm39 cache |
| 2. Find the human ortholog | From MGI's homology report. | MGI HOM_ProteinCoding.rpt |
| 3. Find candidate human variants | For a coding variant, the mouse residue is mapped through the protein alignment to the human MANE Select transcript. The candidates are the ClinVar variants **within 10 residues of the aligned residue**, whatever the change, plus variants with the **same amino-acid change** anywhere in the gene (for example, any R→C). For a splice-site or intronic variant, the candidates are the ClinVar variants in the **splice region of the equivalent intron** (3 exonic and 20 intronic bases at each end, further on the variant's side if it is deeper), plus SNVs at the **same intron offset** (for example, `+1`) in any intron. ClinVar records of 50 bp or more, such as large deletions, are left out. Each candidate is scored only against the submitted variant it was chosen for. | ClinVar variant_summary, human–mouse protein alignment |
| 4. Annotate and score | Each candidate human variant is annotated with VEP on the MANE Select transcript (or MANE Plus Clinical, as for a human query) and scored for variant equivalence. | Ensembl VEP 116, GRCh38 cache |
| 5. Score gene phenotypes | The MGI phenotypes of all the mouse gene's alleles are pooled into one set and scored against the HPO terms of the human gene (Section 5). The submitted variant may be novel and match no MGI allele, so it has no phenotypes of its own. | MGI phenotype reports, HPO gene-to-phenotype file |
| 6. Report | The page also lists every MGI allele of the mouse gene in Mouse Allele Coverage, marking under Matches Submitted Variant the alleles at exactly the submitted position, with their disease models and phenotypes. | Alliance variant–allele file (MGI data), MGI disease-model report |

---

## 3. Reading the results

Every results table has an **i** button beside its heading. Click it for a short explanation of the table and its columns (for Variant Equivalency Scoring, also the tiers). Close it with the × button, the Escape key, or a click outside it.

The screenshots below come from the human query **ACVR1 R206H** (`2:157774114-157774114:C/T`). For each variant, the page shows the sections in this order: Submitted Variant, Genes, Variant Equivalency Scoring, Phenotype Similarity, Mouse Variants Evaluated and Mouse Allele Coverage. Mouse queries have the same order, with Human Variants Evaluated in place of Mouse Variants Evaluated. The results come first; the tables below them give the detail behind them.

### Submitted Human Variant

![Submitted Human Variant table](images/04-submitted-variant.png)

1. **Transcript ID**: the transcript VEP annotated. On human queries this is the MANE Select transcript, or the MANE Plus Clinical transcript when the variant is coding there but not on MANE Select (Section 2). Other transcripts are never used, so a splice-site variant on MANE Select stays a splice-site variant even if the same base is coding in another transcript.
2. **Pfam Domain Name**: the protein domain the variant falls in, if any. It links to InterPro.
3. **PolyPhen Prediction** and **PolyPhen Score**: PolyPhen-2's predicted effect of a missense change. **SIFT Prediction** and **SIFT Score**, below them, are SIFT's prediction (a score below 0.05 is predicted deleterious). Both are shown for reference and are not used in scoring. A submitted mouse variant has SIFT only, because Ensembl has no PolyPhen predictions for mouse. Either can also be missing for a particular transcript (for example, Ensembl has SIFT but no PolyPhen prediction for the MECP2 MANE Select transcript); the field is then left out.
4. **Molecular Consequence**: decides which set of scoring criteria applies (Section 4).
5. **Associated Conditions**: the variant's conditions from ClinVar, each followed by its linked MONDO ID.
6. **Variant Phenotype Terms**: Human Phenotype Ontology (HPO) terms for this variant: the HPO annotations of its Associated Conditions, plus any HPO terms ClinVar cites for the variant itself. Click to list them. A variant can have terms the gene lacks, because the gene's terms come only from the diseases HPO links to the gene. For example, ClinVar cites Ependymoma (HP:0002888) for ACVR1 R206H, a somatic driver in brain tumors, but HPO links ACVR1 only to fibrodysplasia ossificans progressiva.
7. **Gene Phenotype Terms**: every HPO term annotated to the gene. These are used for the gene-level phenotype score.

For a submitted mouse variant, the same two rows list Mammalian Phenotype (MP) terms from MGI: **Variant Phenotype Terms** are the abnormal phenotypes of the MGI alleles at the submitted position and change (none if no allele has it), and **Gene Phenotype Terms** are the abnormal phenotypes of all the gene's alleles, pooled as for Phenotype Similarity.

### Genes

![Genes table](images/05-genes.png)

1. The submitted gene and its ortholog, side by side.
2. **Gene Symbol** links to HGNC (human) or MGI (mouse).
3. **Cross References** gives the Ensembl gene ID and the NCBI Gene ID, each linked to its database.

### Variant Equivalency Scoring

A line above the table says how many of the mouse gene's MGI alleles were evaluated (for ACVR1, 5 of 16); Mouse Allele Coverage, at the bottom of the page, lists them all with the reason any could not be.

![Variant Equivalency Scoring table](images/08-scoring.png)

1. **Scoring Class.** Coding or Splice/Intronic. The class decides which criteria apply.
2. **Equivalency Tier (1–5).** How equivalent the two variants are, from Tier 1 (identical change) to Tier 5 (different consequence). The tier is a coloured chip on the first line and what it rests on (for example, "Same domain") is on the line below (Section 4). A transcript that is not protein-coding (for example, a nonsense-mediated decay transcript) is marked "not used for the allele's tier".
3. **Match columns.** A filled circle (match) or an open circle (no match) for each criterion, the evidence behind the tier. A dash means the criterion does not apply, or neither variant has a value for it. A key above the table shows the circles and the tier colours (Tier 1 darkest). In the downloaded results these values are `true`, `false` and `null`.
4. **Aligned Position.** The mouse residue that aligns with the human residue in a protein alignment. Here human R206 aligns with residue 176 on the shorter transcript, so **AA Position Match** is still a match (filled circle). Click it to see all the gene's transcripts aligned.
   **Local Alignment Identity** is the fraction of the 21 residues centred on the aligned residue (10 on each side) that align to identical residues. Below 0.3, about what unrelated proteins give, the aligned position is uncertain. It is blank when the two variants' residues don't align.
5. **Disease Match.** A filled circle when the allele models at least one of the human variant's conditions (same MONDO ID). It is shown beside the tier, not combined with it.

The screenshot shows four of the 85 rows: tm1Emsh on two transcripts, another R206H knock-in (tm2.1Vlcg), and tm1Mak, a G328V allele. tm1Mak shares the biotype and consequence but not the amino-acid change, the residue or the domain, so it is Tier 4 with open circles for those criteria.

Rows are grouped by allele. Alleles are ordered by their best tier on a protein-coding transcript, then by Disease Match; transcripts within an allele are ordered by tier. The Phenotype Similarity table lists alleles in the same order.

#### All transcripts aligned (Aligned Position)

Clicking a number under **Aligned Position** opens an overview of every transcript scored for that allele, each aligned to the submitted variant's transcript. It shows at a glance whether the variant falls at the equivalent residue in all of them. The example was opened from tm1Emsh on ENSMUST00000469963:

![Every Acvr1 transcript aligned to human ENST00000434821](images/14-transcript-overview.png)

1. **Summary.** How many transcripts are shown and whether the variant residue aligns with the submitted residue in every one of them.
2. **Reference.** The human transcript. Every bar below is drawn on its residue numbering (here 1–509), and the dashed line marks the submitted residue, R206.
3. **The selected transcript**, highlighted. Solid bar: residues that align to the human protein. Dashed line: human residues this transcript lacks (here 30 residues near the start). Coloured strips beneath each bar are Pfam domains, and a purple mark (for example `+44`) shows residues found only in that transcript.
4. **The variant mark.** Green when the transcript's variant residue aligns with the human variant, orange when it falls elsewhere. Here it is labelled R176 but sits on the dashed line: the same residue, numbered differently.
5. **Key** to the bars and marks. Hover over a bar or strip for its residue numbers.

### Phenotype Similarity (human queries)

One row per evaluated allele, in the same order as the scoring table. The allele is shown as its symbol, linked to MGI, with the MGI ID beneath.

![Phenotype Similarity table](images/09-phenotype-similarity.png)

1. **Matched Disease(s).** The human disease whose phenotypes best match the allele. When several diseases tie, all of them are listed, separated by semicolons.
2. **MP Terms Mapped to HPO.** How many of the allele's scored MP terms have a translation to HPO, for example "9 of 17". A low ratio means much of the mouse phenotype cannot be compared.
3. **Variant Phenotype Score.** Similarity to the phenotypes of the variant's own disease(s), from 0 to 1.
4. **Gene Phenotype Score.** Similarity to every phenotype annotated to the human gene, from 0 to 1.
5. **Phenotype term mapping.** Opens the term-by-term breakdown behind a score.

A dash (—) means the allele has no translatable phenotypes, so no score is possible. It does not mean a score of zero.

#### The term mapping panel

![Term mapping breakdown](images/10-term-mapping.png)

Each row follows one mouse phenotype through the calculation:

1. **Translation, weight.** How the MP term maps to HPO (exact, narrow, broad, close or related) and the weight that mapping carries.
2. **Translated to (HPO).** The HPO term the mouse phenotype becomes.
3. **Closest disease term (HPO).** The human disease term that is most similar to it.
4. **Similarity.** The similarity between the two terms, from 0 (unrelated, or related only through a broad organ-system category) to 1 (identical). The note underneath says how the terms are related, for example "mouse term is more general".
5. **The arithmetic.** The score is the average of two sides. The **mouse side** is the sum of weight × similarity divided by the sum of weights; in this example, 3.563 ÷ 7.25 = 0.49. The **human side** is shown under the table.
6. **Human side.** Click it to list every disease (or gene) phenotype term with its closest mouse term and their similarity. The human side is the average of those similarities; in this example, 0.31. The score is (0.49 + 0.31) ÷ 2 = **0.40**.

Rows shaded green have a similarity of 0.5 or more (darker for identical terms). The panel also lists MP terms that have no HPO translation, terms that are not scored, and "normal" annotations.

### Mouse Variants Evaluated

![Mouse Variants Evaluated table](images/07-mouse-variants.png)

1. **Allele Symbol.** Links to the MGI allele page, with the MGI ID beneath.
2. **Transcript ID.** Each allele is listed once per mouse transcript, so one allele can have several rows.
3. **Amino Acid Change.** The change on that transcript. Residue numbers can differ between transcripts and between species. For example, Acvr1 tm1Emsh is R206H on most transcripts but R176H on ENSMUST00000469963.
4. **Associated Diseases.** The allele's disease models, with their MONDO IDs.

The table also shows each allele's Pfam domain (the name, with its linked Pfam ID) and its SIFT prediction and score on that transcript. Columns that are empty for every row, such as Intron and Intron Offset when all the alleles are coding, are hidden. SIFT is shown for reference and is not used in scoring; there is no PolyPhen column, because Ensembl has no PolyPhen predictions for mouse.

#### The alignment panel (Align)

**Align**, beside each Transcript ID, opens a codon-level alignment of the submitted variant's transcript and that row's transcript beneath the row. The example is Acvr1 tm1Emsh on ENSMUST00000469963, a shorter transcript:

![Alignment of human ENST00000434821 with mouse ENSMUST00000469963](images/13-alignment.png)

1. **Summary.** Which residue the submitted residue aligns to (here human R206 to mouse R176) and both codons, then the length and identity of the two proteins and any stretch one of them lacks (this transcript lacks 30 residues of the extracellular domain).
2. **Pfam domains.** One colour per domain, linked to InterPro. Domain lines above and below the sequences show where each protein's domains lie.
3. **The alignment.** For each block of 20 residues: the human codons and residues, a line marking identical (`|`) and different (`.`) residues, then the mouse residues and codons. Bases that differ between the codons are bold red, and the variant residue is highlighted.
4. **Key** to the highlighting and marks.
5. **Show the full alignment.** At first only the 30 residues either side of the variant are shown; this shows the whole protein (and **Show the region around the variant** goes back). **Close** closes the panel, as does clicking **Align** again.

### Mouse Allele Coverage

This section, at the bottom of the page, lists every MGI allele of the mouse gene: which ones VarLift could assess, and why the rest could not be assessed.

![Mouse Allele Coverage table](images/06-coverage.png)

1. **Summary.** How many of the gene's MGI alleles were evaluated, and how many of those have a disease association.
2. **Human Diseases Modeled.** The diseases MGI curates the allele as a model of. "No disease association" means MGI does not list the allele as a disease model. VarLift still scores it.
3. **Evaluated.** `true` means VarLift scored the allele. Evaluated alleles are listed first.
4. **Reason.** Click `false` under Evaluated to see why an allele was not evaluated. Usually the allele has no genomic coordinates in MGI (for example, many knockouts, gene traps and transgenes), or its consequence cannot be scored (for example, a 5′ UTR change).
5. **Phenotypes.** Click to list the allele's MGI phenotypes. "Normal" annotations (see Section 5) are counted separately.

### Mouse queries

For a submitted mouse variant, the page scores each candidate ClinVar variant and lists the candidates in **Human Variants Evaluated**. **Disease Match** is a filled circle when the ClinVar variant has at least one of the diseases modelled by the MGI alleles with the submitted change (same MONDO ID); when no MGI allele has the change, or its alleles model no disease, the column is not shown. Candidates are ordered by their best tier, then by Disease Match. The per-allele Phenotype Similarity is not calculated; **Phenotype Similarity** is compared at the gene level instead.

Above the scoring table, a summary line says how many ClinVar variants the human gene has, how many were evaluated as candidates, and what kinds of variant the rest are. For Mecp2 R133C: ClinVar lists 2,203 variants in MECP2, and 83 were evaluated; of the other 2,120, 500 are stop gained or frameshift, 709 missense, 223 large (50 bp or more), and so on. The kinds are read from the ClinVar variant names (HGVS), not from VEP. Variants that were not evaluated may still be equivalent in a broader sense, most often the same consequence elsewhere in the protein (Tier 4); a link opens all of the gene's variants in ClinVar.

In **Human Variants Evaluated**, **Phenotype Terms** lists the HPO terms ClinVar gives for each candidate, in a dropdown. Many ClinVar records name only a disease, so many candidates have none. These terms are shown for comparison and are not used in the Phenotype Similarity score, which uses the gene's HPO terms.

**Mouse Allele Coverage** lists every MGI allele of the submitted gene. On a mouse query no alleles are compared, so instead of Evaluated the table has **Matches Submitted Variant**: **yes** for the alleles with exactly the submitted position and change (for Mecp2 R133C, Mecp2<sup>tm6.1Bird</sup>), which are listed first. It also shows each allele's type (for example, targeted, null/knockout).

The example below is a Pax6 splice-donor variant (`2:105522966-105522966:G/T`). It shows the Splice/Intronic scoring class. The screenshot shows only the 19 candidates that change the +1 G (of 38 in all):

![Scoring a mouse splice-site variant](images/11-mouse-query-scoring.png)

1. **Scoring Class** is Splice/Intronic, so the coding criteria are not shown.
2. **Intron Match** is a match (filled circle) for c.958+1: the mouse variant is in intron 9 of its transcript and the human variant in intron 11 of the human transcript, but both introns split the coding sequence at the same aligned residue, so they are the same intron.
3. **Intron Offset Match** is a match: the candidates are at the same position relative to the exon (`+1`, the first intronic base).
4. **Equivalency Tier** is 1 (same splice site and offset) for the c.958+1 variants and 4 (different intron) for +1 variants in other introns.
5. **Disease Match** is a match for these candidates: the submitted change is the MGI allele Pax6<sup>Sey-Neu</sup>, a model of aniridia 1, and each of these ClinVar variants lists aniridia 1 among its conditions.

#### Phenotype Similarity (mouse queries)

A submitted mouse variant may be novel, so it may match no MGI allele and have no phenotypes of its own. VarLift therefore compares phenotypes at the gene level: the MGI phenotypes of every allele of the mouse gene are pooled into one set and compared with all HPO terms of the human gene. The table has one row:

![Phenotype Similarity for Mecp2 R133C](images/12-gene-phenotype-similarity.png)

1. **Mouse Phenotypes.** The pooled phenotypes of the mouse gene, for example "Mecp2, all alleles".
2. **Alleles with Phenotypes.** How many of the gene's MGI alleles have phenotype annotations, of all its alleles in Mouse Allele Coverage (for Mecp2, 26 of 68).
3. **MP Terms Mapped to HPO.** How many of the pooled, scored MP terms have a translation to HPO (for Mecp2, 65 of 150).
4. **Human Gene.** The human gene whose HPO terms are the reference, with how many terms it has.
5. **Gene Phenotype Score.** The similarity of the pooled mouse phenotypes to the human gene, from 0 to 1 (Mecp2 against MECP2: 0.68). **Phenotype term mapping** opens the term-by-term breakdown, as for human queries.

A dash (—) means no score is possible: none of the pooled phenotypes can be translated, or the human gene has no HPO annotations (for example, ADAMTS20). The score describes the gene, not the submitted variant, and is the same for every variant in the gene.

---

## 4. How variant equivalence is scored

The equivalency tier measures **how closely two variants make the same molecular change**. It compares annotations; it does not predict pathogenicity.

### Scoring classes

A variant's VEP consequence puts it in one of two classes. Each class has its own criteria.

| Criterion | Coding | Splice/Intronic | Matches when… |
|---|:-:|:-:|---|
| Biotype Match | ✓ | ✓ | both transcripts have the same biotype (for example, protein_coding) |
| Consequence Match | ✓ | ✓ | the variants share a main VEP consequence term. Modifiers such as NMD_transcript_variant are ignored |
| AA Match | ✓ | | the reference and variant amino acids are the same (for example, R/H and R/H) |
| AA Position Match | ✓ | | the residues are at equivalent positions in a protein alignment of the two transcripts |
| Domain Match | ✓ | | the residues are in Pfam domains of the same Pfam clan (any domain at the residue, not only the first). Families outside a clan must be the same family |
| Intron Match | | ✓ | the introns are equivalent: they split the coding sequence at the same aligned residue, with the same codon phase. Introns outside the coding sequence are compared by number |
| Intron Offset Match | | ✓ | both are the same distance from the exon boundary (HGVS style, for example +1 or −2) |
| Disease Match | ✓ | ✓ | the mouse allele models at least one of the human variant's conditions. For a mouse query, the mouse diseases are those of the MGI alleles with the submitted change. Shown beside the tier, not part of it |

- **Coding** consequences include missense, synonymous, stop gained or lost, start lost, frameshift, and in-frame insertions and deletions.
- **Splice/Intronic** consequences include splice donor and acceptor, splice region, and intron variants.
- Other consequences (UTR, non-coding transcript, intergenic) are **not evaluated**.
- **Exon number is not compared.** Exon numbering differs between orthologs and isoforms, and for a coding variant the aligned residue already shows whether the variants are in the same place.

### Equivalency Tier

Each variant pair is placed in a tier according to what it shares, so a tier means the same thing for every gene and query. Missing information cannot raise a tier.

| Tier | Coding | Splice/Intronic |
|:-:|---|---|
| 1 | **Identical change**: the same amino-acid change at the aligned residue, where the proteins align well around it. The label names the Pfam domain the change is in, if any | **Same splice site and offset**: equivalent intron, same offset |
| 2 | **Same residue**: the aligned residue, a different change, including a different type of change (for example, a missense and a stop gained at the same codon). Also an identical change where the alignment around the residue is uncertain, and two truncating variants (stop gained or frameshift) within 10 residues of each other in the alignment | **Same splice site**: equivalent intron, both splice-site or splice-region variants on the same side of the intron |
| 3 | **Same domain**: the same consequence, in Pfam domains of the same clan | **Same intron**: equivalent intron, but not at the same splice site (for example, one variant deeper in the intron, or the two at opposite ends of it) |
| 4 | **Same consequence**: elsewhere in the protein. The amino-acid change may or may not be the same; see AA Match | **Different intron**: both splice or intronic, in introns that are not equivalent |
| 5 | **Different consequence** | **Different consequence** |

The tiers are checked in order and the first that applies is used. An identical amino-acid change counts only at the equivalent residue (Tier 1); the same change at a different residue is usually Tier 3 or 4.

A domain is not required for Tier 1: many disease variants lie outside Pfam domains, and an identical change at a well-aligned residue is equally equivalent there. Instead, Tier 1 requires the alignment around the residue to be reliable: at least 30% of the 21 residues centred on the aligned residue (10 on each side) must align to identical residues (human–mouse orthologs are usually above 80%; unrelated proteins average about 14%). Otherwise the label reads "alignment uncertain" and the pair is Tier 2. The same applies when a protein sequence is unavailable and the alignment can't be checked.

The truncation window (10 residues) and the alignment check (`alignment_flank`, `min_local_identity`) are set in `app/config.yaml` under `scoring`. The truncation window treats a stop a few codons from the human one, which leaves almost the same truncated protein, as more equivalent than a stop elsewhere.

An allele is scored on every mouse transcript it falls in. Its overall rank (Best Tier) comes from its protein-coding transcripts; nonsense-mediated decay and other non-coding transcripts are still shown, but don't set it.

The earlier **Total Score** (the percentage of applicable criteria that match) is still included in the downloaded results, but is no longer shown or used for ordering: the number of applicable criteria changed from row to row, so equal percentages did not mean equal evidence.

### Aligned positions

Residue numbers are not directly comparable between orthologs or isoforms: one protein may have extra residues before the variant (as with the ACVR1 example in Section 3, where human R206 corresponds to residue 176 on one mouse transcript). VarLift therefore aligns the two protein sequences and checks whether the mouse residue is the one aligned to the human residue.

- **Sequences.** The protein sequences of the two transcripts, from the Ensembl peptide files (release 116).
- **Method.** A global alignment (Needleman–Wunsch, with Biopython's `PairwiseAligner`) scored with the BLOSUM62 substitution matrix. Opening a gap costs 10 and each further residue of the gap costs 0.5. A gap at either end of a protein costs slightly more to open (11), so when there is a choice, an extra or missing stretch is placed inside the protein rather than shifting its start.
- **Very long proteins.** When the product of the two protein lengths exceeds 25 million (for example, titin), a full alignment would be too slow. Instead, the 50 residues on each side of the variant are aligned locally (Smith–Waterman, same scoring) against the other protein.
- **Introns.** The same alignment places introns: an intron is identified by the residue where it splits the coding sequence.
- **Local Alignment Identity** is read from the same alignment (see Section 3).

The **Align** and **Aligned Position** panels show this same alignment. In the Align panel, each transcript's coding sequence is then laid under its protein codon by codon, so the bases line up under the residues they encode. The bases are not aligned separately.

### What the tier does not do

- **Null alleles are not treated as matches for loss-of-function variants.** A knockout or null allele is not assumed to be equivalent to a human stop-gain or frameshift, because a null allele does not always produce the same loss of function.
- **PolyPhen and SIFT are not used.** They are shown for reference only.
- The tier describes how alike the two molecular changes are. It is not a probability, and not a measure of clinical confidence.

---

## 5. How phenotype similarity is scored

The phenotype score measures **how closely a mouse allele's phenotype and a set of human phenotypes match, in both directions**: how much of the mouse phenotype the human terms explain, and how much of the human phenotype the mouse reproduces. For human queries it is calculated separately for every evaluated mouse allele. For mouse queries it is calculated once, for the pooled phenotypes of all the mouse gene's alleles (see [Pooled gene score](#pooled-gene-score-mouse-queries) below). The steps are the same in both cases.

### Step 1: Choose the mouse terms to score

VarLift starts with the allele's MGI Mammalian Phenotype (MP) annotations. Three kinds are left out:

- **Top-level system terms** (for example, "nervous system phenotype"). They translate to equally broad HPO terms that disease annotations almost never use.
- **"No abnormal phenotype detected"** (MP:0002169).
- **"Normal" annotations.** Here MGI recorded that a phenotype was examined and found normal. These are shown in the term mapping panel but never scored.

### Step 2: Translate mouse terms to HPO

Each MP term is translated to one or more HPO terms using MGI's curated MP–HPO mappings. Each translation has a weight that reflects how equivalent the two terms are:

| Mapping type (SKOS) | Meaning | Weight |
|---|---|---|
| exactMatch | same phenotype | 1.0 |
| narrowMatch | the HPO term is more specific than the MP term | 0.75 |
| broadMatch | the HPO term is more general than the MP term | 0.75 |
| closeMatch | nearly the same | 0.5 |
| relatedMatch | related, but not a parent or child | 0.25 |

If several MP terms translate to the same HPO term, it counts once, at its highest weight. A few mappings point to HPO terms that HPO has since retired. Each of these was reviewed: it is either redirected to the current term, or dropped where the current term would change the meaning.

### Step 3: Find the closest human term

Each translated HPO term is compared with every term in the human reference set and paired with the **most similar** one. Similarity is measured with the **Lin semantic similarity** on the HPO hierarchy, one of the information-content measures also used by tools such as PhenoDigm (see [Comparison with PhenoDigm](#comparison-with-phenodigm) below):

- **Information content (IC)** of a term = −log(the share of HPO-annotated diseases that have the term or one of its descendants). Rare, specific terms have high IC.
- **Similarity** = 2 × IC(most informative shared ancestor) ÷ (IC(term A) + IC(term B)).

Identical terms score 1. A parent and child score high. Terms that share only a top-level category or an organ system (for example, "Abnormality of the skeletal system") score 0, because sharing an organ system is not phenotypic similarity.

### Step 4: Combine into a score

The score combines two sides, each from 0 to 1:

- **Mouse side = Σ (weight × similarity) ÷ Σ weight**, summed over the allele's translated HPO terms, each paired with its closest human term (Step 3). It asks how much of the mouse phenotype the human terms account for.
- **Human side = the average similarity of each human phenotype term to its closest translated mouse term.** It asks how much of the human phenotype the mouse reproduces. Only terms under "Phenotypic abnormality" (HP:0000118) are used, so inheritance, onset and other clinical modifiers, which no mouse term describes, are left out.

**Score = (mouse side + human side) ÷ 2**, from 0 to 1.

The mouse side alone cannot tell a mouse that reproduces a disease from one that shares a single feature with it: an allele with one well-matched term would score 1 against a disease with fifty features. The human side lowers the score for human features the mouse does not show, including features it was never examined for, so a score well below 1 is expected even for a good model. In the benchmark below, the two-way score ranked the right disease higher than the mouse side alone did. The mouse terms that have no HPO translation are reported in **MP Terms Mapped to HPO** rather than lowering the score.

### Variant score and gene score

- **Variant Phenotype Score.** The human reference set is the HPO annotation of **each of the variant's diseases, one disease at a time**. The highest score is reported, with the disease(s) that reached it. Tied diseases are all listed, because no single disease is the better match.
- **Gene Phenotype Score.** The human reference set is **every HPO term annotated to the human gene**, across all its diseases. Because a gene's terms span all its diseases, no single mouse model is expected to reproduce most of them, so the human side, and with it the gene score, is usually lower than the variant score. A gene score's mouse side well above the variant score's suggests the mouse model resembles a different disease of the same gene.

### Pooled gene score (mouse queries)

A submitted mouse variant has no MGI phenotypes unless it matches an existing allele, and a novel variant matches none. For mouse queries VarLift therefore scores the **gene** rather than the variant:

- **Mouse terms.** The abnormal MP annotations of every MGI allele of the mouse gene are pooled, each term counted once. A term that is abnormal in any allele counts as abnormal; "normal" annotations are listed in the term mapping panel only when no allele of the gene has the term as abnormal. Alleles of other genes listed in Mouse Allele Coverage (for example, other members of a gene cluster) are not pooled.
- **Human reference set.** Every HPO term annotated to the human gene, as for the Gene Phenotype Score.
- **Score.** Steps 1–4 above, applied to the pooled set.

The pooled score asks how well what is known about the mouse gene's phenotypes reflects the human gene's diseases. It does not say whether the submitted variant itself causes those phenotypes.

### Worked example

Acvr1 tm1Emsh (an R206H knock-in) compared with fibrodysplasia ossificans progressiva:

| Mouse phenotype | Weight | Closest FOP term | Similarity | Weight × similarity |
|---|---|---|---|---|
| increased osteochondroma incidence | 0.25 (related) | Osteochondroma | 1.00 | 0.25 |
| vertebral fusion | 1 (exact) | Fused cervical vertebrae | 0.93 | 0.93 |
| short femur neck | 1 (exact) | Abnormal femoral neck morphology | 0.85 | 0.85 |
| … | | | | |
| **Totals** | **7.25** | | | **3.563** |

Mouse side = 3.563 ÷ 7.25 = **0.49**: about half of the mouse phenotype, weighted by translation confidence, is accounted for by FOP's clinical features.

FOP has 52 phenotypic-abnormality terms. Each is paired with its closest translated mouse term:

| FOP phenotype | Closest mouse term (HPO) | Similarity |
|---|---|---|
| Osteochondroma | Osteochondroma | 1.00 |
| Fused cervical vertebrae | Vertebral fusion | 0.93 |
| Abnormal femoral neck morphology | Short femoral neck | 0.85 |
| … | | |
| Hip pain | none related | 0 |
| **Sum over 52 terms** | | **16.333** |

Human side = 16.333 ÷ 52 = **0.31**. Twenty of FOP's features, such as hip pain and limited neck movement, have no related mouse term.

Score = (0.49 + 0.31) ÷ 2 = **0.40**.

### Comparison with PhenoDigm

PhenoDigm (Smedley et al., 2013), used by MGI's Human–Mouse: Disease Connection and by Exomiser, also scores mouse models against human diseases by the semantic similarity of their phenotype terms. Like PhenoDigm, VarLift compares the phenotypes in both directions. It differs in three ways:

- **Crossing between species.** PhenoDigm compares MP and HPO terms directly through a cross-species phenotype ontology (OWLSim), so any mouse term can be matched to a human term through a shared ancestor. VarLift translates MP terms to HPO with MGI's curated mappings and weights each translation by its mapping type (Step 2). Mouse terms with no mapping are reported rather than matched through a distant ancestor.
- **Scoring a pair of terms.** PhenoDigm scores a pair as √(Jaccard × IC), the geometric mean of the overlap of the two terms' ancestors and the information content of their most informative shared ancestor. VarLift uses Lin similarity (Step 3), which is 1 for identical terms, and scores 0 for terms that share only a top-level category or an organ system.
- **Combining.** PhenoDigm combines the best single pair of terms with the average best match taken in both directions, and expresses the result as a percentage of what the disease would score against itself. VarLift averages the two directions (Step 4) on a fixed 0–1 scale, with the mouse side weighted by translation type.

The two scores are therefore not interchangeable, and a VarLift score should not be read as a PhenoDigm percentage.

Smedley D, Oellrich A, Köhler S, et al. PhenoDigm: analyzing curated annotations to associate animal models with human diseases. *Database* 2013;2013:bat025. https://doi.org/10.1093/database/bat025

### How well the score works

The score was benchmarked by asking how highly it ranks a mouse model's known disease among all diseases with HPO annotations. The genes were split in two at random. Choices were compared on one half, and the results below are from the other half, with 95% confidence intervals from resampling genes.

- **MGI's curated disease models** (2,280 scorable model–disease pairs from MGI_DiseaseMouseModel.rpt; 10,581 candidate diseases). The two-way score ranked the curated disease ahead of 87% of other diseases (rank AUC 0.867, 95% CI 0.854–0.882), against 0.832 (0.814–0.850) for the mouse side alone. It put the curated disease in the top 100 for 28% of pairs, against 22%. MGI often curates a model and its phenotypes from the same publication, so these figures are likely optimistic.
- **IMPC knockout lines** (4,627 pairs; 12,880 candidate diseases), with the known diseases of each gene's human ortholog as the answer, an independent test that uses no mouse curation. Both VarLift and PhenoDigm ranked the right disease only slightly better than chance (rank AUC 0.56 and 0.57). PhenoDigm placed it near the top far more often (top 100: 10% against 1.5%). Only 44% of IMPC's phenotype annotations have an MP–HPO mapping (see [Future directions](#future-directions)), and the median IMPC line kept a single translated term.
- **Settings.** Changing the translation weights (for example, all 1, or steeper steps) or the organ-system rule in Step 3 changed rank AUC by 0.01 or less.
- **Gene score.** The two-way score also ranked a mouse allele's own human gene higher among all genes with HPO annotations (rank AUC 0.716 against 0.697). Scores remain higher for genes with many HPO terms, so gene scores for different genes are best compared with care.

The score is meant for comparing a mouse allele with the diseases of a variant, not for diagnosis.

### Future directions

- **Ontology-based matching between species.** VarLift translates mouse terms to HPO through MGI's curated MP–HPO mappings, and a mouse term with no mapping cannot contribute. Many common phenotypes, such as embryonic lethality, abnormal retina morphology and increased body fat, have none. The coverage gap is the main limitation the benchmark found. Matching through a cross-species phenotype ontology, such as uPheno, which places MP and HPO terms in one hierarchy (as PhenoDigm does), would let every mouse term be compared, at the cost of relying on more distant relationships between terms.
- **Genotype-level phenotypes.** MGI annotates phenotypes to genotypes, and VarLift pools all genotypes carrying an allele (see [Limitations](#8-limitations)). Scoring the curated model genotype instead ranked the right disease higher in the benchmark, but VarLift scores an allele, not a known model genotype. Simple rules for choosing genotypes (for example, only those in which the allele's gene is the only one mutated, or the best-scoring genotype) gave no consistent gain, so pooling is kept for now.

---

## 6. Data sources and versions

VarLift runs on local copies of the following resources. The versions below are the ones the current installation uses.

| Resource | Used for | Version or release | Copy taken |
|---|---|---|---|
| **Ensembl VEP** and VEP cache | Annotating human and mouse variants | Release 116 (GRCh38, GRCm39) | — |
| **Ensembl** gene annotation (GFF3) and protein sequences | Gene details, exon boundaries for intron offsets, protein alignments | Release 116 | 2026-10-23 to 2026-11-06 |
| **ClinVar** VCF (GRCh38) | The submitted variant's diseases | File date 2026-10-19 | 2026-10-23 |
| **ClinVar** variant_summary | More diseases and HPO terms; candidate human variants for mouse queries | Weekly file | 2026-10-23 |
| **MGI** HOM_ProteinCoding.rpt | Human–mouse orthologs; NCBI Gene IDs | — | 2026-10-27 |
| **MGI** MGI_DiseaseMouseModel.rpt | Diseases each mouse allele models; the coverage table | — | 2026-10-27 |
| **MGI** ALL_Phenotype.rpt | Phenotypes of each allele | — | 2026-10-27 |
| **MGI** MGI_PhenoGenoMP.rpt | Telling abnormal from "normal" phenotype annotations | — | 2026-11-10 |
| **Alliance of Genome Resources** variant–allele file (mouse, from MGI) | Genomic coordinates of MGI alleles | Alliance 9.0.0 (file generated 2026-04-05) | 2026-10-27 |
| **Mammalian Phenotype Ontology** (MP) | Identifying top-level MP terms | Release 2026-10-29 | 2026-11-10 |
| **Human Phenotype Ontology** (hp.obo) | Term names, hierarchy and similarity | Release 2026-09-01 | 2026-11-10 |
| **HPO annotations** (phenotype.hpoa, genes_to_phenotype.txt) | HPO terms of diseases and genes; information content | Release 2026-09-01 | 2026-10-28 |
| **MP–HPO mappings** (MGI, via the Mouse-Human Mapping Initiative, SSSOM) | Translating mouse phenotypes to HPO | 1,564 mappings; latest curated 2026-06-23 | 2026-10-27 |
| **MONDO** disease ontology | Disease names; converting OMIM, Orphanet and Disease Ontology IDs to MONDO | — | 2026-10-27 |
| **InterPro** (Pfam entries) | Pfam domain names | — | 2026-11-09 |

Download locations for each resource are listed in `app/config.yaml`.

---

## 7. How often the data are updated

VarLift's data are **not updated automatically**. The local copies are refreshed by the VarLift maintainers with the refresh script (`app/data_refresh.py`), which downloads the current files and rebuilds VarLift's lookup tables. The "Copy taken" dates in Section 6 show the current snapshot. Results can differ from the live MGI, ClinVar or HPO websites when those resources have changed since the last refresh.

How often the source resources themselves are released (approximate):

| Resource | Typical release schedule |
|---|---|
| ClinVar | Weekly updates; monthly full releases |
| MGI reports | Updated regularly as curation is added (weekly) |
| Alliance of Genome Resources | A few releases a year |
| HPO and its annotations | About monthly |
| MP ontology | About monthly |
| MONDO | Monthly |
| Ensembl and VEP | A few releases a year (the VEP cache must match the release) |

---

## 8. Limitations

- **Assemblies.** Human coordinates must be GRCh38 and mouse coordinates GRCm39.
- **Variant types.** Only coding, splice-site and intronic variants are scored. Other variants are reported as not evaluated.
- **Structural variants.** VarLift does not assess structural variants such as large deletions, duplications, inversions, translocations or copy-number changes. Input must spell out the reference and alternate bases, and for mouse queries ClinVar records of 50 bp or more are not used as candidates. Mouse alleles of these kinds are not scored.
- **One transcript per human variant.** A human variant is assessed on the MANE Select transcript, or on MANE Plus Clinical when it is coding only there. A change that is coding only in some other isoform is assessed by its consequence on MANE Select (for example, intronic), or reported as not evaluated (for example, when it falls in a UTR there).
- **Associated Conditions come from ClinVar's VCF.** ClinVar's variant_summary file sometimes lists further conditions for the same variant, often somatic tumour types (for ACVR1 R206H, ependymoma and diffuse midline glioma). These are used only when the VCF lists no MONDO-mapped condition, so they usually don't appear and don't contribute phenotype terms.
- **Mouse alleles without coordinates.** Many knockouts, gene traps and transgenes have no genomic coordinates in MGI, so they cannot be scored. They still appear in the Mouse Allele Coverage table, where clicking "false" under Evaluated shows the reason.
- **Orthologs.** Orthologs come from MGI's protein-coding homology report. Genes without a human–mouse ortholog there cannot be mapped.
- **Disease Match uses exact MONDO IDs.** A mouse model of a closely related disease (a parent or child term in MONDO) does not count as a match.
- **Phenotype coverage depends on the MP–HPO mappings.** MP terms without a curated HPO mapping cannot contribute. Check **MP Terms Mapped to HPO** before reading a low score as a poor model. Matching through a cross-species ontology is a planned direction (see [Future directions](#future-directions)).
- **Phenotypes are scored per allele.** MGI phenotypes are annotated to genotypes. VarLift pools all genotypes that carry an allele, including different genetic backgrounds and zygosities.
- **The mouse-query phenotype score pools the whole gene.** It mixes phenotypes from different kinds of alleles (for example, knockouts, conditional alleles, knock-ins and transgenes), and well-studied alleles contribute the most terms. It describes the gene, not the submitted variant.
- **This is a research tool.** It is under active development. Confirm results against the primary resources before relying on them.

---

## 9. Glossary

| Term | Meaning |
|---|---|
| **Allele (MGI)** | A specific mouse gene variant in MGI, for example Acvr1<sup>tm1Emsh</sup>. It may be engineered or spontaneous. |
| **Canonical / MANE Select transcript** | The transcript chosen to represent a gene. MANE Select is the human transcript agreed between Ensembl and NCBI. MANE Plus Clinical transcripts are additional human transcripts needed to report some clinical variants. |
| **ClinVar** | NCBI's public archive of human variants and the conditions submitters report for them. |
| **Equivalency Tier** | VarLift's 1–5 ranking of how alike two variants' molecular changes are (Section 4). Tier 1 is the identical change at the aligned residue. |
| **HPO** | Human Phenotype Ontology: standard terms for human clinical features. |
| **Information content (IC)** | How specific an ontology term is. Rarely used terms have high IC. |
| **Intron offset** | A variant's distance into the intron from the nearest exon, in HGVS style: +1 is the first intronic base after an exon, −2 the second base before the next exon. |
| **Lin similarity** | A measure of how alike two ontology terms are, from 0 to 1, based on their most informative shared ancestor. |
| **MGI** | Mouse Genome Informatics, the host site for the Mouse Genome Database (MGD), which is the authoritative source of mouse phenotypes and human disease model annotations. |
| **MONDO** | Mondo Disease Ontology. It unifies disease IDs from OMIM, Orphanet, the Disease Ontology and others. |
| **MP** | Mammalian Phenotype Ontology: standard terms for mouse phenotypes, used by MGI. |
| **NMD transcript** | A transcript that VEP marks as a likely target of nonsense-mediated decay. It is still scored, but doesn't set an allele's Best Tier. |
| **Ortholog** | The corresponding gene in another species, descended from a single gene in their last common ancestor. |
| **Pfam clan** | A group of related Pfam families that share an evolutionary origin. VarLift's Domain Match counts two domains in the same clan as matching. |
| **Pfam domain** | A conserved protein domain family, as classified by Pfam/InterPro. |
| **Scoring class** | Coding or Splice/Intronic, set by the submitted variant's VEP consequence. It decides which criteria apply (Section 4). |
| **SKOS mapping** | A standard way to describe how two terms relate: exact, narrow, broad, close or related match. |
| **SSSOM** | Simple Standard for Sharing Ontological Mappings: the file format of the MP–HPO mappings. |
| **VEP** | Ensembl Variant Effect Predictor. It annotates a variant's consequences on genes and transcripts. |
