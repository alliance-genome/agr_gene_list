"""The Downloads page's file formats (GENE, PHENOTYPE-ALLIANCE, DISEASE-ALLIANCE TSVs); the FMS's older formats are
read by the toy build in conftest."""
import gzip

from gene_list import readers

TAXON = 'NCBITaxon:559292'


def tsv(tmp_path, name, header, rows):
    path = str(tmp_path / name)
    with gzip.open(path, 'wt') as fh:
        fh.write('#comment\n' + '\t'.join(header) + '\n' + ''.join('\t'.join(r) + '\n' for r in rows))
    return path


GENE_HEADER = ['Taxon', 'SpeciesName', 'GeneId', 'GeneName', 'GeneSymbol', 'GeneSynonyms', 'GeneSystematicName',
               'GeneSecondaryIds', 'GeneCrossReferences', 'GeneBioTypeId', 'GeneBioTypeName',
               'GeneAllianceAutomatedDescription', 'GeneMODAutomatedDescription', 'GeneMODDescription', 'Assembly',
               'Chromosome', 'StartPosition', 'EndPosition', 'Strand']


def test_read_genes_from_the_gene_file(tmp_path):
    path = tsv(tmp_path, 'GENE_TSV_SGD.tsv.gz', GENE_HEADER, [
        [TAXON, 'S. cerevisiae', 'SGD:S000000944', 'MAG1', 'MAG1', 'MMS5|mag1', 'YER142C', 'SGD:L000000976',
         'NCBI_Gene:856884|UniProtKB:P22134 (GCRP)|RefSeq:NM_001179015.1|PDB:1ABC', 'SO:0001217', 'protein_coding_gene',
         'Enables DNA glycosylase activity.', '', '3-methyl-adenine DNA glycosylase', 'R64-5-1', 'chrV', '455060',
         '456384', '-'],
        ['NCBITaxon:6239', 'C. elegans', 'WB:WBGene1', 'x', 'x-1', '', '', '', '', '', '', '', '', '', '', '', '', '',
         '']])
    genes = list(readers.read_genes(path, TAXON))
    assert len(genes) == 1                                         # other species' rows are left out
    g = genes[0]
    assert (g['id'], g['symbol'], g['systematic'], g['synonyms'], g['secondary_ids']) == \
        ('SGD:S000000944', 'MAG1', ['YER142C'], ['MMS5', 'mag1'], ['SGD:L000000976'])
    assert g['xrefs'] == {'ncbi': ['856884'], 'uniprot': ['P22134'], 'refseq': ['NM_001179015.1']}
    assert g['description'] == 'Enables DNA glycosylase activity.'
    assert g['synopsis'] == '3-methyl-adenine DNA glycosylase'
    assert (g['chromosome'], g['start'], g['end'], g['strand'], g['biotype']) == ('chrV', 455060, 456384, '-',
                                                                                  'SO:0001217')


def test_read_phenotypes_from_the_downloads_file(tmp_path):
    header = ['Taxon', 'SpeciesName', 'Model ID', 'Model Symbol', 'Model Type', 'Allele ID', 'Allele Symbol',
              'Gene ID', 'Gene Symbol', 'Phenotype Statement', 'Phenotype Statement Terms', 'Experimental Condition',
              'Source', 'Reference']
    row = lambda allele, gene, statement, terms, ref: [TAXON, 'S', '', '', '', allele, '', gene, '', statement,  # noqa
                                                       terms, '', 'SGD', ref]
    path = tsv(tmp_path, 'PHENOTYPE-ALLIANCE_TSV_SGD.tsv.gz', header, [
        row('', 'SGD:S1', 'increased <i>heat</i> sensitivity',
            'increased (APO:0000004)|heat sensitivity (APO:0000147)', 'PMID:1'),
        row('SGD:A1', 'SGD:S1', 'increased <i>heat</i> sensitivity',
            'increased (APO:0000004)|heat sensitivity (APO:0000147)', 'PMID:1'),     # the same, via an allele
        row('SGD:A2', 'SGD:S2', 'inviable', 'inviable (APO:0000112)', 'PMID:2'),
        row('SGD:A3', '', 'inviable', 'inviable (APO:0000112)', 'PMID:3'),          # no gene
        row('', 'SGD:S3', 'tail movement variant', '', 'PMID:4')])                  # no term IDs
    assert list(readers.read_phenotypes(path, {'SGD:S1', 'SGD:S2', 'SGD:S3'})) == [
        ('SGD:S1', ['APO:0000004', 'APO:0000147'], 'increased heat sensitivity', 'PMID:1'),
        ('SGD:S2', ['APO:0000112'], 'inviable', 'PMID:2')]


def test_read_disease_from_the_downloads_file(tmp_path):
    header = ['Taxon ID', 'Species Name', 'Model ID', 'Model Symbol', 'Model Type', 'Model Association',
              'Allele IDs', 'Allele Symbols', 'Allele Association', 'Gene IDs', 'Gene Symbols', 'Gene Association',
              'Disease Qualifier', 'Disease ID', 'Disease Name', 'Evidence Code', 'Evidence Code Abbreviation',
              'Evidence Code Name', 'Based On ID', 'Reference']
    row = lambda model, allele, gene, assoc, doid, ev, based, ref: [  # noqa: E731
        TAXON, 'M', model, '', '', '', allele, '', '', gene, '', assoc, '', doid, '', '', '', ev, based, ref]
    path = tsv(tmp_path, 'DISEASE-ALLIANCE_TSV_MGI.tsv.gz', header, [
        row('', '', 'MGI:1', 'is_implicated_via_orthology', 'DOID:1', 'automatic', 'HGNC:5|RGD:7', 'PMID:1'),
        row('MGI:M1', 'MGI:A1', 'MGI:2', 'is_implicated_in', 'DOID:2', 'author statement', '', 'MGI:9'),
        row('MGI:M2', 'MGI:A2', 'MGI:2', 'is_implicated_in', 'DOID:2', 'author statement', '', 'MGI:9'),  # again
        row('MGI:M3', 'MGI:A3', 'MGI:3', 'is_not_implicated_in', 'DOID:3', 'author statement', '', 'MGI:8'),
        row('MGI:M4', 'MGI:A4', '', 'is_model_of', 'DOID:4', 'author statement', '', 'MGI:7')])        # no gene
    assert list(readers.read_disease(path, {'MGI:1', 'MGI:2', 'MGI:3'})) == [
        ('MGI:1', 'DOID:1', 'is_implicated_via_orthology', 'automatic', 'HGNC:5|RGD:7', 'PMID:1'),
        ('MGI:2', 'DOID:2', 'is_implicated_in', 'author statement', '', 'MGI:9'),
        ('MGI:3', 'DOID:3', 'is_not_implicated_in', 'author statement', '', 'MGI:8')]


def test_gene_file_keeps_genes_not_other_features(tmp_path):
    """MGI's and WormBase's GENE files list enhancers and binding sites too: genes are kept by SO type (is_a)."""
    from gene_list import build
    so = {'SO:0000704': {'is_a': []}, 'SO:0001217': {'is_a': ['SO:0000704']},          # protein_coding_gene
          'SO:0000165': {'is_a': []},                                                    # enhancer
          'SO:0000167': {'is_a': [], 'parents': ['SO:0000704']}}                         # promoter: part_of only
    types = build.gene_types(so)
    assert {'SO:0000704', 'SO:0001217'} <= types and not {'SO:0000165', 'SO:0000167'} & types
    blank = [''] * (len(GENE_HEADER) - 11)
    path = tsv(tmp_path, 'GENE_TSV_MGI.tsv.gz', GENE_HEADER, [
        [TAXON, 'M', 'MGI:1', 'a', 'Abc1', '', '', '', '', 'SO:0001217', 'protein_coding_gene'] + blank,
        [TAXON, 'M', 'MGI:2', 'e', 'Enh1', '', '', '', '', 'SO:0000165', 'enhancer'] + blank])
    assert [g['id'] for g in readers.read_genes(path, TAXON, types)] == ['MGI:1']
    assert [g['id'] for g in readers.read_genes(path, TAXON)] == ['MGI:1', 'MGI:2']
