# Gene List Explorer

Gene List Explorer takes a list of genes and shows their annotations, enriched terms, how they are connected and,
where a SPELL exists, how they are expressed. It combines SGD's Gene List Analysis with WormBase and Alliance
SimpleMine, for every species of the [Alliance of Genome Resources](https://www.alliancegenome.org).

Each species has its own page. A landing page at `/` has a species pull-down like SimpleMine's, plus **Any
species**, which looks a list up in every species at once. With one species picked, its "start from" buttons (GO
term, phenotype, disease, anatomy, …) open that species' page with the term search ready. `/data-sources`
lists where each species' data comes from (static/data-sources.html; edit it when a source changes), and `/tools`
what each species has and how each tool works, with the outside libraries and their versions (static/tools.html;
edit it when a tool changes).

| Page | Species | Data beyond the Alliance release |
|---|---|---|
| `/sgd/` | *Saccharomyces cerevisiae* | SGD download files, SGD SPELL |
| `/wb/` | *Caenorhabditis elegans* | WormBase SimpleMine fields, WormBase variants, WormBase SPELL |
| `/mgi/` | *Mus musculus* | — |
| `/rgd/` | *Rattus norvegicus* | — |
| `/zfin/` | *Danio rerio* | — |
| `/fb/` | *Drosophila melanogaster* | — |
| `/xbxl/` | *Xenopus laevis* | — |
| `/xbxt/` | *Xenopus tropicalis* | — |
| `/human/` | *Homo sapiens* | — |

The development site is https://genelist.dev.yeastgenome.org.

## What a page does

- **Input.** Paste or upload names or IDs: MOD IDs, symbols, systematic names, synonyms, NCBI, UniProt, Ensembl,
  RefSeq or PANTHER IDs. You can also start from a GO term, phenotype or human disease, with options for more
  specific terms, GO evidence groups and associations inferred via orthology. SGD adds regulator targets, complex,
  pathway, protein domain, GO slim term, chemical and paper; SGD and WormBase add a gene's top co-expressed genes in
  SPELL.
  - Terms can be searched or browsed: ontologies as a tree opened a level at a time, other term sets (complexes,
    pathways, GO slim…, up to 2,000 terms) as one list.
  - An SGD phenotype can be limited to one qualifier (decreased, increased, normal…); by default "normal" (no
    phenotype observed) is left out, as in SGD's Gene List Analysis.
  - A PANTHER family ID stands for every gene in the family.
  - On the *X. laevis* page, a name without `.L`/`.S` stands for both homeologs; on the WormBase page an operon or
    TreeFam ID stands for all its genes.
  - Matching can be case-sensitive, which tells human ATG5 from mouse Atg5. Duplicates can be kept.
- **Genes.** One row per input, with the columns you choose (AG Grid, 10 rows per page, TSV download). The columns
  cover:
  - identifiers, descriptions and coordinates;
  - GO, phenotypes, disease, expression, alleles and variants;
  - interactions, orthologs in every Alliance species, and paralogs;
  - MOD-specific data, such as SGD regulation, complexes, PTMs and feature status, or WormBase sequence names.

  The table can also be downloaded for every gene of the species.
- **Enrichment.** GO biological process, molecular function and cellular component, phenotype and human disease;
  mouse, zebrafish, fly, Xenopus and WormBase add anatomy (where the genes are expressed, from the Alliance
  expression file's anatomy terms: EMAPA, ZFA, FBbt, XAO, WBbt; WormBase also counts the tissues of its
  high-throughput expression clusters, SimpleMine's "Genomic Study Tissue", as WormBase's TEA does, via
  `[anatomy] gene_props`);
  SGD adds phenotypes with their qualifier (each observable and qualifier pair, such as "resistance to chemicals:
  decreased", as SGD's Gene List Analysis enriches them, "normal" left out), transcriptional regulators, complexes,
  pathways and protein domains.
  - **Test:** each term is a hypergeometric test against the genes with any annotation of that kind, with
    Benjamini-Hochberg FDR and Bonferroni correction over every term that has genes in the background (not only
    the terms the list shares). Annotations count for each term's ancestors (not for qualified phenotypes).
  - **Folding:** terms with exactly the same list genes as a better term are folded into it.
  - **WormBase Enrichment Suite filters (option):** test only the terms WormBase's TEA/PEA/GEA would (Angeles-Albores
    et al. 2016; microPublication Biology 2018): at least 33 genes (50 for phenotypes), no set of sister terms where
    one has more than 95% of their genes together, and no parent whose children all stay. Same rule for every
    species; GO, phenotype and anatomy only (`analysis.tea_terms`).
  - **Links:** term names link to the term's page.
  - **GO Term Finder (option):** SGD's GO Term Finder for every species, with
    [go-termfinder-python](https://pypi.org/project/go-termfinder-python/) (the Python port of the Perl
    GO::TermFinder that SGD, CGD and MGI run). One GO aspect at a time; the background is every gene with a GO
    annotation, or a list the user pastes; evidence codes can be left out (their annotations no longer count, the
    genes stay in the background); Bonferroni, simulation (1,000 random lists, up to 500 genes) or no correction,
    with an optional false discovery rate (50 random lists; the page leaves it out for lists over 500 genes unless
    ticked, as it takes most of the time: 1,140 SGD genes take ~12 s with it, 1 s without); the page asks for each
    aspect separately and shows each as soon as it is done; list genes without an annotation count in the list
    size, as in GO::TermFinder. Each aspect's table downloads as TSV. Its GO tree is drawn as CGD's GO Term Finder
    draws it (after GO::View): the enriched terms (the best 60 at most) with every ancestor up to the root,
    coloured by p-value, and the list genes in boxes under their most specific enriched terms; laid out in layers
    on the page with Cytoscape, with zoom, pan and a PNG download (`goterms.GoTools.graph`). Memory: a species' GO
    Term Finder data (about 100 MB for SGD, 360 MB for MGI) is set up on first use, in 1-4 seconds, and kept only
    for the species used last (`goterms.MAX_SPECIES`).
- **GO Slim.** SGD's GO Slim Mapper for every species: how many list genes each term of a GO slim covers (annotated
  to it or a more specific term), next to the genome's count, and which list genes no chosen term covers. The slims
  are the GO Consortium's subsets in go-basic.obo: the Alliance slim (`goslim_agr`), the generic slim and, for
  SGD, MGI and FlyBase, the species' own (`goslim_yeast`, `goslim_mouse`, `goslim_drosophila`). Builds keep them in
  the `term_subsets` table; a build made before that has no GO Slim tab until it is rebuilt.
- **Sequences.** SGD's Gene/Sequence Resources, for SGD (S288C) so far: each list gene's genomic DNA (for a
  protein-coding gene from the start codon to the stop codon, with any introns; otherwise the whole feature), with
  up to 10,000 bases up- and downstream; its coding DNA (the CDS pieces joined); or its protein (the coding DNA
  translated, with the yeast mitochondrial code for mitochondrial genes); and any stretch of a chromosome (up to
  2,000,000 bases; end before start for the minus strand), each reverse-complemented if asked, as FASTA, with
  Alliance JBrowse 2 links. They come from the Alliance's genome files, the genome FASTA and the gene models
  (GFF3) that Alliance JBrowse 2 shows (`[extra_files]` `genome` and `gene_models`, the latter per release via
  `{release}`), kept in the `genome` and `gene_models` tables (`gene_list.sequences`). Checked against SGD's
  own ORF files (orf_genomic_all, orf_coding_all, orf_trans_all): all 6,722 ORFs identical in genomic DNA, coding
  DNA and protein. Pseudogenes have no CDS in the gene models; as on SGD, their coding sequence is the whole
  feature. Other species need their genome and gene model URLs in their config (their genomes are larger: the
  build keeps whole chromosomes in SQLite, which suits yeast's 12 Mb).
  Any gene's DNA (as shown) or region of up to 50,000 bases also gives, as SGD's EMBOSS restrict and remap do,
  its **restriction fragments** (each enzyme that cuts: its site, cuts and fragment sizes; and the enzymes that do
  not cut) and a **six-frame translation** with the cut sites marked. The enzymes are SGD's choice (`-enzyme all
  -sitelen 4`): the commercially available ones with sites of 4 or more bases, one per set of isoschizomers with
  the same site and cuts. They are the only data not from the Alliance or GO: REBASE, as bundled with Biopython
  (pinned in `pyproject.toml`, so the REBASE release changes only with it).
  **Restriction Mapper** (SGD's): `?tool=restriction` maps the restriction sites of the first gene (any strain,
  with flanks) or of a pasted sequence (in the banner; FASTA or bases, IUPAC codes allowed): a line along the
  sequence for each enzyme with its cuts coloured by its ends (5' overhang, 3' overhang, blunt end; Biopython's
  `is_5overhang`/`is_3overhang`/`is_blunt`), and SGD's filters, enzymes with each kind of end or a six-base site,
  cutting once, twice, at most twice or 3 times. Fragments in order and by size, the overhang length, the enzymes
  that do not cut, and TSVs of both. SGD's `/restrictionMapper?seqname=X&type=cut once` becomes
  `?tool=restriction&seqname=X&type=cut once` (`seqname=` and `type=` with SGD's option names are read).
  **Variant Viewer** (SGD's, `gene_list.variants`): how the other strains differ from S288C. At build time, for each
  ORF, its locus (start to stop codon with introns, and the DNA up to the neighbouring genes, at most 1 kb each
  side) is aligned in every strain to S288C's: each strain's locus is found in its own genome (its gene model plus
  a margin), exact shared 20-mers anchor the alignment and only the stretches between them are aligned base by
  base (Biopython's PairwiseAligner). The differences (SNPs, insertions, deletions; stretches a strain's contig
  does not reach), and each strain's DNA and protein identity to S288C (gaps left out, as SGD's scores), are kept
  in the build (`strain_variants`, `variant_loci`; about 90 s for SGD's 6,710 ORFs x 11 strains). The page:
  for a list, a heatmap of the identities (strains clustered); for a gene, its locus drawn with its exons, its
  InterPro domains (`domain_spans`, from SGD's domain file) and a tick per variant, a table of the variants
  (region, SNP effect: synonymous, missense with the amino acid change, nonsense, stop lost; indels in-frame or
  frameshift; which strains), and the loci aligned. Unlike SGD's viewer, which compared only the strains' gene
  models, the strains' genomes are compared, so a strain whose gene model starts later (ACT1) still shows its
  intron's variants. `?tool=variants`; each gene row of the Sequences tab has "Variants".
  **Strain Alignment** (SGD's, `gene_list.alignment`): a gene's protein and coding DNA aligned across S288C and the
  other strains that have it, with Clustal Omega 1.2.4 (Debian's `clustalo` in the image; SGD aligned with the same
  version). The proteins are aligned on request (most genes in well under a second, MDN1/REA1 in about 8 s; the
  last 200 kept); the coding DNA is laid onto the protein alignment codon by codon, so its gaps fall between codons
  (SGD aligned the DNA on its own). Each column is coloured as on SGD (the share of its residues that are the most
  common one, gaps left out: 100%, 90-99%, 75-89%, less), residues that differ from S288C are marked, and Clustal
  Omega's guide tree of the strains is drawn. Per strain: length, identity to S288C, differences. Downloads: the
  alignment and the sequences (FASTA) and the tree (Newick). `?tool=strain-alignment` takes SGD's
  `/strainAlignment?locus=ACT1&type=dna` parameters; each gene row of the Sequences tab has "Align strains".
  **Pattern Matching** (SGD's PatMatch, `gene_list.patmatch`): a short DNA or peptide pattern, in PatMatch's
  syntax (IUPAC codes, J/O/B/Z, `[ ]`, `[^ ]`, `( )`, `{m,n}`, `<` `>`), searched in a whole dataset: ORF coding
  DNA, ORF genomic DNA (with 1 kb up- and downstream, or none), the DNA between features, the chromosomes, ORF
  proteins (every ORF, Dubious ones too, as SGD's datasets have them); or another strain's genome, coding DNA and
  proteins. Both strands, up to 3 mismatches (insertions, deletions, substitutions; plain patterns only, 3 for 7
  residues or more, as on SGD) and SGD's hit limits. The pattern becomes a regular expression for the `regex`
  package, whose fuzzy matching gives the mismatches; hits are chosen as SGD's nrgrep reports them (no overlaps,
  the first to end, the shortest). The DNA between features is the genome less every feature in SGD_features.tab
  (the `features` table), as SGD makes its NotFeature dataset. Checked against SGD's PatMatch: the same hits for
  its example patterns in every dataset, and the same counts with mismatches (an end can differ by one residue
  where a mismatch could fall either side). Where they differ, SGD is off: its reverse strand mis-reads patterns
  with `{m,n}` repeats, and its `<` on the reverse strand means that strand's 3' end. `?tool=patmatch` takes SGD's
  link parameters (`pattern`, `seqtype`, `dataset`, `genome`, `strand`, `mismatch`, `max_hits`); the Sequences tab
  has it too, and can search only the list's genes. The genes with hits open in a new tab, as a list.
  **PCR primers** (SGD's Primer Design): Primer3 (`primer3-py`, `gene_list.primers`) with SGD's settings, in a
  gene's genomic DNA with up to 1 kb on each side (any strain) or a pasted sequence; the target is counted from the
  start codon (negative: upstream; SGD's default is 500 to 900), with SGD's limits on primer length, Tm, GC and
  complementarity, an optional maximum product size and "force the 3' ends to the target's ends". The five best
  pairs, each product with its primers marked, and a TSV. `?tool=primers` is Primer Design on its own (its banner,
  the primers above the sequences, a pasted sequence in the banner; `&genes=X` runs it for the first gene, the
  replacement for SGD's `/primer3?name=X`); `&analysis=primers` in a `?tool=sequences` link does it too. primer3-py
  has no Linux ARM wheel, so the Dockerfile compiles it in a builder stage.
  **Other strains (SGD):** the same per-gene sequences for SGD's assemblies of 11 other strains (CEN.PK, D273-10B,
  FL100, JK9-3d, RM11-1a, SEY6210, Sigma1278b, SK1, W303, X2180-1A, Y55: SGD's 2015 assemblies, SK1's from 2018),
  several at once as on SGD, each FASTA header starting GENE_STRAIN. Each comes from one GFF3 in SGD's archive
  (`sequence/strains/`) with the strain's gene models and, after `##FASTA`, its genome (contigs, named by accession
  as SGD shows them); genes match by SGD ID. A strain's gene is its own model (W303's ACT1 has no intron), and a
  gene a strain lacks is listed as missing. Strain genomes stay in SQLite (`strain_contigs`, `strain_gene_models`)
  and each request reads only the stretch it needs (`substr`), so the 11 strains (about 130 Mb) add no memory. The
  region box is for S288C only.
- **Chromosome map.** Where the list's genes are on the chromosomes, asked for by WormBase users: the
  chromosomes side by side to one scale, each gene a tick with its name (names pushed apart so they don't overlap;
  a chromosome with more genes than fit shows ticks and a count), its position on hover and its page on click. The
  physical map (Mb, from the gene file's coordinates) is there for every species; WormBase also has its genetic
  map (cM, SimpleMine's genetic map positions with their errors, centred on 0 cM), shown first, and SGD has its
  own (cM from the centromere: SGD_features.tab's genetic positions, then `genetic_map.tab`'s two-point mapping
  data for the genes it lacks; 665 genes, also a gene table column; `&kind=genetic` opens it). Chromosomes are the
  sequences with at least 10 genes, unplaced scaffolds left out, in natural order (`gene_list.chromosomes`); their
  lengths are the genome's (SGD) or the assembly's, from the FASTA index Alliance JBrowse 2 keeps for it
  (`chrom_sizes`, `chromosome_lengths`; every other species), else the extent of their genes. SVG, PNG and TSV
  downloads.
- **Start from a chromosome region** (FlyBase's CytoSearch, RGD's region search). A "Chromosome region" choice
  beside the term searches: a chromosome and start/end, or a typed region (`chrIV:100000-200000`; the chromosome
  written loosely), gives the genes overlapping it (or wholly inside it) in order, to download or analyze
  (`GET region-genes`; `?region=` opens it).
- **Combine lists** (RGD's OLGA). Under an analyzed list, a second pasted list gives the genes in both, in either and
  in only one, each analyzable.
- **Links to a tool.** `<mod>/?tool=go-term-finder`, `<mod>/?tool=go-slim`, `<mod>/?tool=sequences`,
  `<mod>/?tool=primers`, `<mod>/?tool=restriction`, `<mod>/?tool=patmatch`,
  `<mod>/?tool=strain-alignment`, `<mod>/?tool=variants`, `<mod>/?tool=pathways`, `<mod>/?tool=interactions`,
  `<mod>/?tool=genome-snapshot` or `<mod>/?tool=chromosome-map`
  opens that tool once the list is analyzed, for a MOD's own GO Term Finder, GO Slim Mapper and sequence links;
  adding `&genes=ATG1,ATG13` (commas, spaces or semicolons) fills in the list and runs it at once. `?genes=` alone
  opens the gene table.
  With sequences, `&emboss=restrict` or `&emboss=remap` (the names in SGD's links) also opens the
  first gene's restriction fragments or six-frame translation, and `&strains=W303,SK1` picks the strains.
- **Pathways** (SGD: YeastPathways). A tab with the list genes' pathways (each with the list genes in it and its
  size), every pathway filterable by name, and a pathway's page: its enzymes, EC numbers (ExPASy links), genes and
  references, its genes one click from analysis, and a link to it on YeastPathways (pathway.yeastgenome.org,
  SRI's Pathway Tools) for its diagram. From SGD's weekly `biochemical_pathways.tab` (`pathway_steps`, besides the
  gene sets enrichment uses); names are shown as plain text (YeastPathways' carry HTML). `?tool=pathways`, with
  `&pathway=<name or words>` to open one. Reactions, compounds and diagrams need a current YeastCyc export from
  SGD (its archive's is from 2014).
- **Interactions** (SGD's Interaction Search and Interactions pages). Under the network, each list gene's
  interaction partners from the Alliance interaction files: one row per gene, partner and kind (physical, genetic,
  other molecular) with the interaction types (BioGRID's, without the files' cut-off "(sensu biogrid"), assays,
  records and references; each gene's partner counts by kind and how many are both physical and genetic (SGD's
  Venn). Filter, download, or analyze the partners. `?tool=interactions` puts them first and adds ten partners to
  the network, so one gene's interactions show.
- **Genome Snapshot** (SGD's `/genomesnapshot`). `?tool=genome-snapshot`, no list needed: the features on each
  chromosome as a graph (whole genome, or each chromosome's ORFs and other features) or a table (SGD:
  SGD_features.tab's rows placed on a chromosome and the 2-micron plasmid's genes from its GFF,
  `chromosome_features`, ORFs split by status; other species: genes by biotype); the genes under each GO slim
  term (SGD: gene products, genes and complexes, from its own `go_slim_mapping.tab`, complexes kept in
  `complex_slims`, plus "annotated to unknown", the genes with ND to the aspect; others:
  their GO slim from annotations), the largest 30 first; and SGD's phenotype slim terms, counted as SGD's page
  counts them (the term's genes plus its children's genes); other species, the genes under each broad category of
  their phenotype ontology (`PHENOTYPE_GROUPS`: WBPhenotype, MP, HPO, XPO, FBcv; ZFIN's affected ZFA systems). A GO or phenotype bar opens its genes as a list
  (`gene_list.snapshot`).
- **Network.** Connections among the list genes:
  - protein-protein, genetic and other molecular interactions, and SGD regulation;
  - SPELL co-expression, co-cited papers and paralogs;
  - shared GO terms, phenotypes, diseases, complexes, pathways and domains.

  The defaults suit each species' data: interactions only where the species has plenty, otherwise shared GO. It
  can add outside genes that connect several list genes, draw shared terms as nodes, and pick out an enrichment
  term's genes. There are three layouts.
- **Expression** (SGD and WormBase). The SPELL datasets where the list genes are most co-expressed, from SPELL's
  multi-gene search over the first 200 genes. A heatmap shows up to 1,000 list genes, in clustered or list order,
  with a values download.
- **Download annotations.** Every annotation of the list genes, by type, as TSV.
- **Moving between species.** The species name in the header is a pull-down of every species; picking one opens it
  with the list in the box. *Orthologs of this list in* opens another species with the list's orthologs instead
  (best matches, best both ways, or all), with the gene-to-ortholog mapping to download.

## How it works

Nothing is fetched from the Alliance while the app runs. The only exception is the Expression tab, which asks the
MOD's SPELL.

1. `gene-list fetch` downloads the files named in a species' `mod.toml`:
   - the Alliance release's files from its Downloads page (www.alliancegenome.org/downloads, listed by
     `/api/downloads`): files made for that release. The Alliance file management system (`fms.alliancegenome.org`)
     lists a release's files too, but its snapshot carries many over from earlier releases (in 9.3.0: paralogy
     from 2023, disease and orthology from 9.0.0), so it gives only what the Downloads page lacks: the ontologies,
     paralogy (DIOPT's), WormBase's GFF, human's GAF (RGD's newest upload, `fetch.FMS_LATEST`: it is filed
     under the next release before that release's snapshot exists), and the phenotype files of WormBase, ZFIN and
     FlyBase, whose Downloads page files have no phenotype term IDs (`fetch.FMS_ONLY`; SCRUM-7160). Human and
     Xenbase have no alleles, so their configs name no variant file. The manifest records each file's source and
     date. The current release is the one the Alliance website serves, once the FMS has its snapshot; the FMS's own
     current release can lag the website by days;
   - the species' *extra files*: the GO Consortium's GAF and GO ontology (every species but human), MOD downloads
     and SPELL's precomputed co-expression.
2. `gene-list build` loads them into one SQLite database per species and switches the site to it. Builds take
   seconds to a minute.
3. `gene-list serve` serves every species from one FastAPI process. Each species keeps its enrichment term sets in
   memory, and its build is read-only.

Each species has an *instance directory*:

```
<root>/                 e.g. /srv/gene-list/sgd
  mod.toml              the species' settings (a copy of configs/<mod>.toml, made by init)
  raw/<release>/        the Alliance release's files and manifest.json (URLs, MD5s)
  raw/extras/           the extra files and manifest.json (URL, ETag, Last-Modified, size)
  builds/<stamp>/       gene_list.sqlite for one build (the newest three are kept)
  current               symlink to the build being served
```

## Running it locally

Requires Python 3.12 or newer.

```sh
python3 -m venv .venv
.venv/bin/pip install -e '.[dev]'

# one species: set up, download (about 1 minute), build (seconds), serve
.venv/bin/gene-list init data/sgd --config configs/sgd.toml
.venv/bin/gene-list fetch data/sgd               # the current Alliance release; --release 9.2.0 for another
.venv/bin/gene-list build data/sgd
.venv/bin/gene-list serve data/sgd --port 8010   # then open http://localhost:8010/sgd/

# every species
for m in sgd wb mgi rgd zfin fb xbxl xbxt human; do
  .venv/bin/gene-list init data/$m --config configs/$m.toml
  .venv/bin/gene-list update data/$m
done
.venv/bin/gene-list serve data/{sgd,wb,mgi,rgd,zfin,fb,xbxl,xbxt,human} --port 8010   # http://localhost:8010/
```

**Downloads.** All nine species download about 1.5 GB. SGD's extra files are about 450 MB, mostly InterPro domains
and the Literature Guide; WormBase's variants are 130 MB.

**Memory.** Serving all nine uses about 4 GB.

**AG Grid.** Locally, AG Grid loads from jsDelivr. The Docker image ships its own copy.

## Command line

```
gene-list init ROOT --config configs/<mod>.toml   create an instance directory
gene-list fetch ROOT [--release X.Y.Z]           download the release's files and the extra files
gene-list build ROOT [--release X.Y.Z]           build from raw/<release>/ (default: newest) and serve it
gene-list update ROOT [--force]                  fetch the current release and extra files; build if the release,
                                                 an extra file, or the files the config names changed
gene-list status ROOT                            the live build and the build history
gene-list rollback ROOT [BUILD]                  serve the previous (or given) build
gene-list serve ROOT [ROOT...] [--host H] [--port P]
```

`update` downloads an extra file again only when its ETag, or without one its date and size, has changed. If an
extra file's server can't be reached, it keeps the copy from the last update (with a warning) rather than failing.

## Configuration (`configs/<mod>.toml`)

```toml
[mod]
key = "sgd"                       # the page's path (/sgd/)
name = "SGD"
title = "SGD Gene List Explorer"
species = "Saccharomyces cerevisiae"
taxon = "NCBITaxon:559292"
gene_url = "https://www.yeastgenome.org/locus/{local_id}"   # {id} = SGD:S000000001, {local_id} = S000000001
spell_url = "https://www.alliancegenome.org/spell/sgd"     # optional: turns on the Expression tab
example = "ATG1\nATG13\n..."      # the Example button
# homeolog_suffixes = [".L", ".S"]     # X. laevis: a name without the suffix stands for every homeolog
# logo / homepage                      # override the masthead logo and MOD home page (api.MOD_BRANDING)

[files]                           # Alliance release files: data type = sub type, as the Downloads page lists them
GENE = "SGD"                      # required: genes and their automated descriptions
# GAF = "HUMAN"                   # GO annotations: needed unless [extra_files] gaf gives the GO site's file
PHENOTYPE-ALLIANCE = "SGD"
DISEASE-ALLIANCE = "SGD"
EXPRESSION-ALLIANCE = "SGD"
INTERACTION-MOL = "SGD"
INTERACTION-GEN = "SGD"
VARIANT-ALLELE = "SGD"
ORTHOLOGY-ALLIANCE = "COMBINED"
PARALOGY = "SGD"                  # (FMS)
# GFF = "WB"                      # (FMS) WormBase: sequence names, WormPep IDs, interpolated map positions
# Older configs' FMS names still work: BGI and GENE-DESCRIPTION-TSV (= GENE), PHENOTYPE, VARIANT-ALLELE by taxon

[ontologies]                      # ONTOLOGY files by kind; a kind can list several
go = "GO"                         # required
disease = "DOID"
feature_type = "SO"
phenotype = "APO"                 # fly: ["FBCV", "FBBT"]
# anatomy = "WBBT"                # anatomy ontology of the expression file (not needed when another kind
                                  # already loads it: fly FBBT and zebrafish ZFA are phenotype ontologies)

[anatomy]                         # optional: gene fields whose tissue names also count as anatomy annotations
# gene_props = ["sm:study_tissue"]  # WormBase SimpleMine's Genomic Study Tissue (names matched exactly to terms)
# prefix = "WBbt"                   # the anatomy terms the names are matched to
# label = "Anatomy (expression, incl. high-throughput)"

[phenotype]                       # optional: which of an annotation's terms is its phenotype term
terms = ["FBcv:phenotypic_class", "FBbt"]   # "PREFIX" or "PREFIX:namespace", best first
                                            # default: the first term that is not a qualifier

[extra_files]                     # optional: files the Alliance release does not have (gene_list/extras.py)
gaf = "https://current.geneontology.org/annotations/gaf/YEAST-mod.gaf.gz"    # GO annotations from the GO site
go_ontology = "https://current.geneontology.org/ontology/go-basic.obo"       # and the GO ontology to match
base = "https://s3-us-west-2.amazonaws.com/sgd-archive.yeastgenome.org/curation/"
regulation = "literature/regulation.tab"     # relative URLs are joined to base

[strains]                         # optional: other strains for the Sequences tab, one GFF3 each with ##FASTA
base = "https://s3-us-west-2.amazonaws.com/sgd-archive.yeastgenome.org/sequence/strains/"
W303 = "W303/W303_SGD_2015_JRIU00000000/W303_JRIU00000000_SGD.gff.gz"     # downloaded like the extra files

[links]                           # optional: term pages by ID prefix ({id}, {local}, {name}), e.g.
# GO = "https://www.yeastgenome.org/go/{id}"
```

Extra-file kinds, and what each adds:

| Kind | File | Adds |
|---|---|---|
| `gaf` | GO site `annotations/gaf/<CODE>-mod.gaf.gz` (YEAST, CAEEL, MOUSE, RAT, DANRE, DROME, XENLA, XENTR) | GO annotations, in place of the Alliance release's GAF (the same files); taken again only when a new Alliance release is built (or with `update --force`), so GO data changes in step with the release; human keeps the Alliance file, which RGD makes with HGNC IDs and RNA genes |
| `go_ontology` | GO site `ontology/go-basic.obo` | the GO ontology, in place of the Alliance release's; taken again with the GAF |
| `regulation` | SGD `literature/regulation.tab` | regulator enrichment and input; directed regulation edges; columns; download |
| `complex` | SGD `literature/molecularComplexes.tab` | enrichment, input, shared-complex edges, column, download |
| `pathway` | SGD `literature/biochemical_pathways.tab` | enrichment, input, shared-pathway edges, column, download |
| `domain` | SGD `calculated_protein_info/domains/domains.tab` (InterPro) | enrichment, input, shared-domain edges, column, download |
| `goslim` | SGD `literature/go_slim_mapping.tab` | input, column, download |
| `chemical` | SGD `literature/phenotype_data.tab` (chemicals of mutant phenotypes) | input, column, download |
| `ptm` | SGD `literature/posttranslational_modifications.tab` | column, download |
| `literature` | SGD `literature/gene_literature.tab` | paper input, co-cited paper edges, paper counts, download |
| `complementation` | SGD `literature/functional_complementation.tab` | column, download |
| `protein_properties` | SGD `calculated_protein_info/protein_properties.tab` | download |
| `features` | SGD `chromosomal_feature/SGD_features.tab` | feature status (Verified, Uncharacterized, Dubious) column; PatMatch's NotFeature; Genome Snapshot inventory; genetic map positions |
| `genetic_map` | SGD `chromosomal_feature/genetic_map.tab` (two-point mapping data, no longer updated) | genetic map positions SGD_features.tab lacks |
| `chrom_sizes` | the FASTA index (.fai) of the assembly Alliance JBrowse 2 shows (`s3.amazonaws.com/agrjbrowse/fasta/`) | chromosome lengths for the chromosome map and the Genome Snapshot (every species but SGD, whose build has the genome) |
| `two_micron` | SGD `chromosomal_feature/scerevisiae_2-micron.gff` | the 2-micron plasmid's genes and length (Genome Snapshot) |
| `coexpression` | SPELL `/api/downloads/coexpression_genes*.tsv.gz` (top 100 per gene) | co-expressed genes input, co-expression edges, column, download |
| `refseq` | NCBI RefSeq genome annotation GFF | RefSeq IDs (column and input); no species uses it since the GENE files carry RefSeq IDs (SGD, WormBase, Xenbase; 9.3.0) |
| `variants` | WormBase `c_elegans.PRJNA13758.{WS}.variations.vcf.gz` | variants with the genes they affect |
| `simplemine` | WormBase SimpleMine's source file (Wen Chen, Caltech `.../sourceFile/c_elegans/SimpleMineSourceData.csv`) | the *WormBase SimpleMine* columns (transcripts, operons, protein domains, TreeFam, RefSeq mRNA/protein, RNAi clones, genetic map, balancers, transcription factors, RNAi/allele phenotypes, non-silent alleles, interacting genes, expression pattern/genomic study tissue and stage, expression clusters, references); transcript, WormPep, RefSeq, RNAi clone, operon and TreeFam IDs as input |

`{WS}` in a URL becomes the newest WormBase release on ftp.ebi.ac.uk that has the file.

## Deploying with Docker (`deploy/`)

One container, `gene-list`, serves every species that has a live build in `${GL_DATA_ROOT:-/srv/gene-list}`. It
listens on `localhost:8010`. `deploy/glctl` wraps the same commands as the command line:

```
./glctl image                    (re)build the image from this checkout; a running app switches to it
./glctl init MOD                 create /srv/gene-list/MOD from configs/MOD.toml (in the image)
./glctl update MOD... [--force]  download and build what changed, then restart once (MOD... or all)
./glctl build MOD... [RELEASE]   rebuild from downloaded files, then restart once (MOD... or all)
./glctl status MOD | rollback MOD [BUILD]
./glctl start | stop | restart | logs
```

**First install:**

```sh
git clone https://github.com/alliance-genome/agr_gene_list.git && cd agr_gene_list/deploy
./glctl image
for m in sgd wb mgi rgd zfin fb xbxl xbxt human; do ./glctl init $m; done
./glctl update all
./glctl start
```

**Deploying new code:** `git pull && ./glctl image`.

**Updating data:** `./glctl update all` (or a few species) updates each species in turn and restarts the app once at
the end, if anything was built. The restart reloads every species, so the site answers 502 for about 40 s. To rebuild
several species, name them all in one `./glctl build` (or `update --force`), never one command per species: each
command restarts the app, and restarts in a row keep the site down long enough to set off the Alliance health check
alarm (HealthCheck-SPELL-Gene-List).

**Changing a species' settings:** a species' `mod.toml` under `/srv/gene-list/` is a copy of the repo config.
1. Edit the copy, or replace it with the new repo version after checking it still matches the old one and keeping
   a backup.
2. Run `./glctl update MOD`. Files newly named in `[files]` are downloaded and the species is rebuilt.

**Adding a species:**
1. Add `configs/<mod>.toml` and commit it.
2. On the server, run `./glctl image` first, because `init` copies the config from the image.
3. Run `./glctl init <mod> && ./glctl update <mod>`. The running app picks it up on the restart.
4. Optionally add the species to `MOD_ORDER`, and its logo and home page to `MOD_BRANDING` in `api.py`.

**Settings in `deploy/.env`:**

| Variable | Default | Purpose |
|---|---|---|
| `GL_BIND` | `127.0.0.1` | `0.0.0.0` to serve a load balancer; allow the port only from its security group |
| `GL_PORT` | `8010` | host port |
| `GL_DATA_ROOT` | `/srv/gene-list` | instance directories |
| `GL_MODS` | every species with a build | a subset to serve, e.g. `sgd wb` |
| `GL_MEM`, `GL_CPUS` | `6g`, `2` | container limits; nine species use about 4 GB |

The compose project is named `gene-list`, so it never touches SPELL's containers, whose compose file is also in a
directory called `deploy`.

**Keeping data current.** Alliance releases come a few times a year. SGD's download files and SPELL's
co-expression files change weekly. A weekly cron entry such as this would cover both:

```
0 6 * * 1 cd /home/ubuntu/agr_gene_list/deploy && ./glctl update all >> $HOME/gene-list-update.log 2>&1
```

## API

Each species has its API under `/<mod>/api/`, documented at `/api/docs`:

| Endpoint | Purpose |
|---|---|
| `GET config` | the page's settings: columns, categories, term kinds, network kinds and defaults |
| `POST resolve` | identifiers to genes: `{text, case_sensitive, keep_duplicates}` |
| `GET terms?kind=&q=` | search terms (GO, phenotype, disease, complex, paper, co-expressed gene, …) |
| `GET term-genes?kind=&term=` | the genes of a term (`descendants`, `evidence`, `orthology`, `top`) |
| `POST table` | the gene table (`rows` from resolve, `columns`, `with_ids`, `format: json\|tsv`, `all_genes`) |
| `POST enrichment` | enrichment (`genes`, `categories`, `fdr`, `min_count`) |
| `GET go-term-finder/options` | the GO evidence codes of the species, with annotation counts |
| `POST go-term-finder` | GO Term Finder (`genes`, `aspects`, `exclude_evidence`, `correction`, `fdr`, `cutoff`, `background`) |
| `POST go-term-finder/graph` | one aspect's GO tree: nodes and edges (the same fields, plus `aspect`) |
| `GET go-slims`, `POST go-slim` | the species' GO slims and their terms; the GO Slim Mapper (`genes`, `slim`, `aspect`, `terms`) |
| `POST sequences` | each gene's sequence (`genes`, `kind`: genomic, coding or protein, `up`, `down`, `reverse`, `strains`: default S288C) |
| `POST sequence-region` | a chromosome region (`chrom`, `start`, `end`, `reverse`) |
| `POST chromosome-map` | where the genes are on the chromosomes (`genes`, `kind`: physical or genetic), with the chromosomes to draw |
| `POST primers` | PCR primers (`gene` and `strain`, or `sequence`; `start`, `end`; `max_product`, `force_ends`; length, Tm, GC and complementarity limits) |
| `POST sequence-analysis` | restriction fragments or a six-frame translation (`analysis`: restriction or six-frame; a `gene` with `kind`, `up`, `down`, or `chrom`, `start`, `end`; `reverse`; `max_cuts`; `strain` for a gene) |
| `POST network` | nodes and edges (`kinds`, `min_evidence`, `neighbors`, `term_nodes`) |
| `GET region-genes` | the genes in a chromosome region (`chrom`, `start`, `end`, `within`), in order |
| `POST interactions` | the genes' interactions, one row per gene, partner and kind, and partner counts (`genes`, `kinds`) |
| `GET genome-snapshot` | the features on each chromosome, and the genes under each GO slim term and broad phenotype |
| `POST annotations` | one annotation type as TSV |
| `POST orthologs` | the list's orthologs in one species (`genes`, `species`, `level`: `best`, `best_reverse`, `all`) |
| `POST expression`, `POST expression/{dataset}` | the SPELL datasets for a list, and one dataset's values |

Across species: `GET /api/species`, `POST /api/any/resolve` and `POST /api/any/table`.

## Development

```
src/gene_list/
  fetch.py      Alliance release files (Downloads page, else FMS); retries on network errors
  extras.py     extra files (MOD downloads, SPELL, NCBI, WormBase) and their readers
  readers.py    readers for the Alliance files
  build.py      the SQLite build, switching and pruning builds
  analysis.py   per-species queries: identifiers, gene table, downloads, term search, enrichment, network
  api.py        the FastAPI app: per-species routes, Any species, landing page
  cli.py        gene-list command
  static/       index.html + app.js (species page), landing.html + landing.js, branding.js, style.css, img/
configs/        one config per species
deploy/         docker-compose.yml, glctl
tests/          pytest with a toy release written in the Alliance formats (tests/conftest.py)
```

```sh
.venv/bin/python -m pytest          # 43 tests, under a second, no network
.venv/bin/pyflakes src tests
```

- **Code style:** PEP 8 with lines up to 120 characters.
- **Packaging:** files under `static/` must be listed as package data in `pyproject.toml` (`static/*`,
  `static/img/*`, `static/vendor/*`), or the Docker image will not have them.

## License

MIT; see [LICENSE](LICENSE).
