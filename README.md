# Gene List Analysis

Paste or upload a list of genes, or start from a GO term, phenotype or human disease (with or without more
specific terms; GO by evidence group; disease with or without associations inferred via orthology), and get, for
each species (SGD, WormBase, mouse, rat, zebrafish, fly, Xenopus laevis and tropicalis, and human, each at
/<mod>/):

- **Genes**: a table with one row per gene and the columns you choose. These cover identifiers, description,
  biotype, coordinates, NCBI/Ensembl/UniProt/PANTHER IDs, GO annotations, phenotypes, disease, expression,
  alleles, interactions, and orthologs in every Alliance species. The table can be downloaded for the list or for
  all genes of the species, like WormBase SimpleMine.
- **Enrichment**: GO biological process, molecular function and cellular component, phenotype and human disease
  terms. Each is a hypergeometric test against the genes with any annotation of that kind, with
  Benjamini-Hochberg FDR and Bonferroni correction. Annotations are propagated to ancestor terms, and terms with
  the same list genes as a better term are folded into it.
- **Network**: protein-protein, genetic and other molecular interactions among the list genes, and genes sharing
  specific GO terms, phenotypes or diseases. It can add the outside genes that connect the most list genes.
- **Expression**: the SPELL datasets in which the list genes are most co-expressed (SPELL's multi-gene search),
  with a heatmap of the list genes in each.
- **Download annotations**: every GO, phenotype, disease, expression, interaction, ortholog and allele annotation
  of the list genes, as TSV.

The landing page (/) has a species pull-down like SimpleMine's: picking a species opens its page with the list,
and **Any species** looks the list up in every species and shows one table with a Species column, from which one
species' genes can be opened for enrichment, network and expression. Names can be matched case-sensitively, which
tells human ATG5 from mouse Atg5.

All data come from the files of an Alliance release, downloaded and built into one SQLite database per MOD.
Nothing is fetched from the Alliance while the app runs, apart from the expression tab, which asks the MOD's
SPELL.

## Data

`gene-list fetch` reads the release's file list from the Alliance file management system
(`fms.alliancegenome.org`) and downloads the files named in the MOD's `mod.toml`:

| Data | Alliance file (type / sub type) |
|---|---|
| Genes, names, synonyms, cross-references, coordinates | BGI / MOD |
| Automated descriptions | GENE-DESCRIPTION-TSV / MOD |
| GO annotations | GAF / MOD, ONTOLOGY / GO |
| Phenotypes | PHENOTYPE / MOD, ONTOLOGY / APO or WBPhenotype |
| Disease | DISEASE-ALLIANCE / MOD, ONTOLOGY / DOID |
| Expression | EXPRESSION-ALLIANCE / MOD |
| Interactions | INTERACTION-MOL / MOD, INTERACTION-GEN / MOD |
| Orthologs | ORTHOLOGY-ALLIANCE / COMBINED |
| Alleles and variants | VARIANT-ALLELE / taxon |
| Feature types | ONTOLOGY / SO |
| Paralogs | PARALOGY / MOD |
| WormBase sequence names, WormPep IDs, interpolated map positions | GFF / WB |

A MOD can add its own download files under `[extra_files]` in `mod.toml` (see `gene_list/extras.py`). SGD adds
these from sgd-archive.yeastgenome.org, updated weekly:

| Data | SGD file | Used for |
|---|---|---|
| Transcriptional regulation | literature/regulation.tab | regulator enrichment and input, regulation network, gene table, download |
| Complexes (Complex Portal) | literature/molecularComplexes.tab | enrichment, input, shared-complex network, gene table, download |
| Pathways (YeastPathways) | literature/biochemical_pathways.tab | enrichment, input, shared-pathway network, gene table, download |
| Protein domains (InterPro) | calculated_protein_info/domains/domains.tab | enrichment, input, shared-domain network, gene table, download |
| Post-translational modifications | literature/posttranslational_modifications.tab | gene table, download |
| Literature Guide | literature/gene_literature.tab | paper counts in the gene table, download |
| Functional complementation | literature/functional_complementation.tab | gene table, download |
| Protein properties | calculated_protein_info/protein_properties.tab | download |
| GO slim | literature/go_slim_mapping.tab | list input, gene table, download |
| Chemicals in mutant phenotypes | literature/phenotype_data.tab | list input, gene table, download |
| Co-expression (SPELL's top 100 per gene) | SGD SPELL downloads | list input, co-expression network, gene table, download |

Both MODs also add RefSeq transcripts from NCBI's RefSeq annotation of the genome (matched by NCBI Gene ID), and
WormBase adds every variant with the genes it affects from the WormBase release's `variations.vcf.gz` (`{WS}` in
the URL is the newest release that has the file).

`gene-list update` downloads an extra file again only when its ETag (or, without one, its date or size) changes, and rebuilds when the Alliance
release or any extra file changed.

## Running it

```sh
python -m venv .venv && .venv/bin/pip install -e '.[dev]'
.venv/bin/gene-list init data/sgd --config configs/sgd.toml
.venv/bin/gene-list fetch data/sgd          # current release; --release 9.2.0 for another
.venv/bin/gene-list build data/sgd
.venv/bin/gene-list serve data/sgd data/wb --port 8010
```

Then open http://localhost:8010/sgd/. `gene-list update ROOT` fetches the current release and builds it if it is
new; `status` and `rollback` work like SPELL's.

On a server, use Docker (`deploy/`):

```sh
cd deploy
./glctl image
./glctl init sgd && ./glctl init wb
./glctl update sgd && ./glctl update wb
./glctl start
```

The app listens on localhost:8010. Set `GL_BIND=0.0.0.0` in `deploy/.env` to serve a load balancer.

## Tests

```sh
.venv/bin/python -m pytest
```
