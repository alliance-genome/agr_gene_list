"""A toy SGD-like instance written in the Alliance file formats: 8 genes, a small GO and phenotype ontology."""
import gzip
import json
import os

import pytest

from gene_list import build, config

TAXON = 'NCBITaxon:559292'
GENES = [  # id, symbol, systematic, synonyms, ncbi, uniprot
    ('SGD:S1', 'ATG1', 'YGL180W', ['APG1'], '852696', 'P53104'),
    ('SGD:S2', 'ATG13', 'YPR185W', ['APG13'], '856316', 'Q06628'),
    ('SGD:S3', 'ATG17', 'YLR423C', ['APG17'], '851142', 'Q06410'),
    ('SGD:S4', 'ACT1', 'YFL039C', [], '850504', 'P60010'),
    ('SGD:S5', 'CDC28', 'YBR160W', ['SRM5'], '852457', 'P00546'),
    ('SGD:S6', 'TUB1', 'YML085C', ['SHARED'], '855060', 'P09733'),
    ('SGD:S7', 'TUB2', 'YFL037W', ['SHARED'], '850506', 'P02557'),
    ('SGD:S8', 'HHF1', 'YBR009C', [], '852298', 'P02309'),
]
OBO = """format-version: 1.2

[Term]
id: GO:0008150
name: biological_process
namespace: biological_process

[Term]
id: GO:0006914
name: autophagy
namespace: biological_process
subset: goslim_agr
subset: goslim_yeast
is_a: GO:0008150

[Term]
id: GO:0000045
name: autophagosome assembly
namespace: biological_process
synonym: "autophagic vacuole formation" EXACT []
synonym: "autophagy" EXACT []
synonym: "PAS formation" NARROW []
is_a: GO:0006914

[Term]
id: GO:0007010
name: cytoskeleton organization
namespace: biological_process
subset: goslim_agr
subset: gocheck_do_not_annotate
is_a: GO:0008150

[Term]
id: GO:0005575
name: cellular_component
namespace: cellular_component

[Term]
id: GO:0005737
name: cytoplasm
namespace: cellular_component
subset: goslim_agr
is_a: GO:0005575

[Term]
id: GO:0003674
name: molecular_function
namespace: molecular_function

[Term]
id: GO:0004672
name: protein kinase activity
namespace: molecular_function
is_a: GO:0003674

[Term]
id: GO:0000001
name: old term
namespace: biological_process
is_obsolete: true
"""
APO = """format-version: 1.2

[Term]
id: APO:0000001
name: phenotype
namespace: observable

[Term]
id: APO:0000003
name: decreased
namespace: qualifier

[Term]
id: APO:0000087
name: resistance to chemicals
namespace: observable
is_a: APO:0000001

[Term]
id: APO:0000112
name: inviable
namespace: observable
is_a: APO:0000001
"""
DOID = """format-version: 1.2

[Term]
id: DOID:4
name: disease
namespace: disease_ontology

[Term]
id: DOID:162
name: cancer
namespace: disease_ontology
synonym: "malignant neoplasm" EXACT [UMLS_CUI:C0006826]
synonym: "Cancer" EXACT []
synonym: "tumour" RELATED []
is_a: DOID:4
"""
SO = """[Term]
id: SO:0001217
name: protein_coding_gene
"""


def gz(path, text):
    with gzip.open(path, 'wt') as fh:
        fh.write(text)


def tsv(path, header, rows, comment='#\n# test file\n#\n'):
    gz(path, comment + '\t'.join(header) + '\n' + ''.join('\t'.join(r) + '\n' for r in rows))


def write_release(d):
    os.makedirs(d, exist_ok=True)
    bgi = {'metaData': {}, 'data': [{
        'symbol': sym, 'name': sym.lower() + ' protein', 'soTermId': 'SO:0001217', 'geneSynopsis': 'About ' + sym,
        'basicGeneticEntity': {
            'primaryId': gid, 'taxonId': TAXON, 'synonyms': syn, 'secondaryIds': ['SGD:L%s' % gid[-1]],
            'crossReferences': [{'id': gid, 'pages': ['gene']}, {'id': 'SGD:' + sysn, 'pages': ['gene/spell']},
                                {'id': 'NCBI_Gene:' + ncbi}, {'id': 'UniProtKB:' + up}]
            + ([{'id': 'PANTHER:PTHR11588'}] if sym.startswith('TUB') else []),
            'genomeLocations': [{'assembly': 'R64', 'chromosome': 'chrI', 'startPosition': 100 * i,
                                 'endPosition': 100 * i + 50, 'strand': '+'}]}}
        for i, (gid, sym, sysn, syn, ncbi, up) in enumerate(GENES, 1)]}
    gz(os.path.join(d, 'bgi.json.gz'), json.dumps(bgi))
    gz(os.path.join(d, 'desc.tsv.gz'), '#\n\nSGD:S1\tATG1\tA kinase.\n')
    go = [('S1', 'GO:0000045', 'P'), ('S2', 'GO:0000045', 'P'), ('S3', 'GO:0000045', 'P'), ('S4', 'GO:0007010', 'P'),
          ('S6', 'GO:0007010', 'P'), ('S7', 'GO:0007010', 'P'), ('S5', 'GO:0008150', 'P'), ('S8', 'GO:0008150', 'P'),
          ('S1', 'GO:0004672', 'F'), ('S5', 'GO:0004672', 'F'), ('S1', 'GO:0005737', 'C'), ('S8', 'GO:0007010', 'P')]
    gaf = '!gaf-version: 2.2\n' + ''.join(
        'SGD\t%s\tX\t%s\t%s\tPMID:1\tIDA\t\t%s\tname\t\tprotein\ttaxon:559292\t20200101\tSGD\t\t\n'
        % (g, 'NOT|involved_in' if (g, t) == ('S8', 'GO:0007010') else 'involved_in', t, a) for g, t, a in go)
    gz(os.path.join(d, 'gaf.gaf.gz'), gaf)
    for name, text in (('go.obo.gz', OBO), ('apo.obo.gz', APO), ('doid.obo.gz', DOID), ('so.obo.gz', SO)):
        gz(os.path.join(d, name), text)
    pheno = {'metaData': {}, 'data': [
        {'objectId': 'SGD:S1', 'phenotypeStatement': 'decreased resistance to chemicals',
         'phenotypeTermIdentifiers': [{'termId': 'APO:0000003', 'termOrder': 1}, {'termId': 'APO:0000087',
                                                                                  'termOrder': 2}],
         'evidence': {'publicationId': 'PMID:2'}},
        {'objectId': 'SGD:S2', 'phenotypeStatement': 'inviable',
         'phenotypeTermIdentifiers': [{'termId': 'APO:0000112', 'termOrder': 1}],
         'evidence': {'publicationId': 'PMID:3'}},
        {'objectId': 'SGD:A99', 'phenotypeStatement': 'inviable',
         'phenotypeTermIdentifiers': [{'termId': 'APO:0000112', 'termOrder': 1}], 'evidence': {}}]}
    gz(os.path.join(d, 'pheno.json.gz'), json.dumps(pheno))
    tsv(os.path.join(d, 'disease.tsv.gz'),
        ['Taxon', 'SpeciesName', 'DBobjectType', 'DBObjectID', 'DBObjectSymbol', 'AssociationType', 'DOID',
         'DOtermName', 'WithOrtholog', 'InferredFromID', 'InferredFromSymbol', 'ExperimentalCondition', 'Modifier',
         'EvidenceCode', 'EvidenceCodeName', 'Reference', 'Date', 'Source'],
        [[TAXON, 'S. cerevisiae', 'gene', 'SGD:S5', 'CDC28', 'implicated_via_orthology', 'DOID:162', 'cancer',
          'HGNC:1771', '', '', '', '', 'ECO:1', 'orthology', 'PMID:4', '2020', 'Alliance'],
         [TAXON, 'S. cerevisiae', 'allele', 'SGD:A1', 'x', 'is_implicated_in', 'DOID:162', 'cancer', '', '', '', '', '',
          'ECO:1', 'x', 'PMID:4', '2020', 'SGD'],
         [TAXON, 'S. cerevisiae', 'gene', 'SGD:S6', 'TUB1', 'is_not_implicated_in', 'DOID:162', 'cancer', '', '', '',
          '', '', 'ECO:1', 'x', 'PMID:6', '2020', 'SGD']])
    tsv(os.path.join(d, 'expr.tsv.gz'), ['Species', 'SpeciesID', 'GeneID', 'GeneSymbol', 'Location', 'StageTerm',
                                         'AssayID', 'AssayTermName', 'CellularComponentID', 'AnatomyTermID',
                                         'Source', 'Reference'],
        [['S. cerevisiae', TAXON, 'SGD:S4', 'ACT1', 'actin cortical patch', '', 'MMO:1', 'microscopy', 'GO:0030479',
          '', 'SGD', 'PMID:5']])
    tsv(os.path.join(d, 'ortho.tsv.gz'), ['Gene1ID', 'Gene1Symbol', 'Gene1SpeciesTaxonID', 'Gene1SpeciesName',
                                          'Gene2ID', 'Gene2Symbol', 'Gene2SpeciesTaxonID', 'Gene2SpeciesName',
                                          'Algorithms', 'AlgorithmsMatch', 'OutOfAlgorithms', 'IsBestScore',
                                          'IsBestRevScore'],
        [['SGD:S5', 'CDC28', TAXON, 'S. cerevisiae', 'HGNC:1771', 'CDK1', 'NCBITaxon:9606', 'Homo sapiens', 'x', '9',
          '9', 'Yes', 'Yes'],
         ['HGNC:1771', 'CDK1', 'NCBITaxon:9606', 'Homo sapiens', 'SGD:S5', 'CDC28', TAXON, 'S. cerevisiae', 'x', '9',
          '9', 'Yes', 'Yes'],
         ['SGD:S1', 'ATG1', TAXON, 'S. cerevisiae', 'HGNC:12558', 'ULK1', 'NCBITaxon:9606', 'Homo sapiens', 'x', '6',
          '9', 'Yes', 'Yes'],
         ['SGD:S1', 'ATG1', TAXON, 'S. cerevisiae', 'HGNC:13480', 'ULK2', 'NCBITaxon:9606', 'Homo sapiens', 'x', '6',
          '9', 'Yes', 'No'],
         ['SGD:S1', 'ATG1', TAXON, 'S. cerevisiae', 'HGNC:19703', 'ULK3', 'NCBITaxon:9606', 'Homo sapiens', 'x', '2',
          '9', 'No', 'No']])
    tsv(os.path.join(d, 'alleles.tsv.gz'), ['Taxon', 'AlleleId', 'AlleleSymbol', 'VariantId', 'AlleleAssociatedGeneId',
                                            'VariantAffectedGeneId', 'VariantsTypeName', 'MostSevereConsequenceName'],
        [[TAXON, 'SGD:A1', 'cdc28-1', '', 'SGD:S5', '', '', '']])

    def mitab(a, b, method, itype, extra_a='-', taxa=('559292', '559292'), types=('protein', 'protein')):
        cells = ['-'] * 42
        cells[0], cells[1], cells[2], cells[3] = a, b, extra_a, '-'
        cells[6] = 'psi-mi:"MI:0018"(%s)' % method
        cells[8] = 'pubmed:%d' % (abs(hash(a + b + method)) % 1000)
        cells[9], cells[10] = 'taxid:%s' % taxa[0], 'taxid:%s' % taxa[1]
        cells[11] = 'psi-mi:"MI:0915"(%s)' % itype
        cells[12] = 'psi-mi:"MI:0463"(biogrid)'
        cells[13] = 'biogrid:1'
        cells[20], cells[21] = ['psi-mi:"MI:0326"(%s)' % t for t in types]
        cells[35] = 'false'
        return '\t'.join(cells) + '\n'

    head = '#ID(s) interactor A\tID(s) interactor B\n'
    gz(os.path.join(d, 'mol.tsv.gz'), head
       + mitab('entrez gene/locuslink:852696', 'uniprotkb:Q06628', 'two hybrid', 'physical association')
       + mitab('entrez gene/locuslink:852696', 'entrez gene/locuslink:856316', 'pull down', 'association')
       + mitab('uniprotkb:Q06410', 'uniprotkb:P53104', 'two hybrid', 'association')
       + mitab('uniprotkb:Q06410', 'uniprotkb:P00000', 'two hybrid', 'association')        # unknown partner
       + mitab('uniprotkb:Q06410', 'uniprotkb:P53104', 'x', 'y', taxa=('559292', '9606'))  # other species
       + mitab('entrez gene/locuslink:850504', 'entrez gene/locuslink:855060', 'x', 'association',
               types=('protein', 'small molecule')))
    gz(os.path.join(d, 'gen.tsv.gz'), head
       + mitab('entrez gene/locuslink:999', 'entrez gene/locuslink:850506', 'genetic interference', 'suppression',
               extra_a='entrez gene/locuslink:YFL039C'))
    # the FMS's formats under the Downloads page's names (test_readers has the page's formats)
    files = {'GENE': 'bgi.json.gz', 'GENE-DESCRIPTION-TSV': 'desc.tsv.gz', 'GAF': 'gaf.gaf.gz',
             'PHENOTYPE-ALLIANCE': 'pheno.json.gz', 'DISEASE-ALLIANCE': 'disease.tsv.gz',
             'EXPRESSION-ALLIANCE': 'expr.tsv.gz',
             'ORTHOLOGY-ALLIANCE': 'ortho.tsv.gz', 'VARIANT-ALLELE': 'alleles.tsv.gz', 'INTERACTION-MOL': 'mol.tsv.gz',
             'INTERACTION-GEN': 'gen.tsv.gz', 'ONTOLOGY-GO': 'go.obo.gz', 'ONTOLOGY-APO': 'apo.obo.gz',
             'ONTOLOGY-DOID': 'doid.obo.gz', 'ONTOLOGY-SO': 'so.obo.gz'}
    with open(os.path.join(d, 'manifest.json'), 'w') as fh:
        json.dump({'release': '9.9.0', 'files': {k: {'file': v, 'url': 'test://' + v} for k, v in files.items()}}, fh)


CONFIG = os.path.join(os.path.dirname(__file__), '..', 'configs', 'sgd.toml')


@pytest.fixture
def instance(tmp_path):
    root = str(tmp_path / 'sgd')
    os.makedirs(os.path.join(root, 'raw'))
    with open(CONFIG) as src, open(os.path.join(root, 'mod.toml'), 'w') as dst:
        dst.write(src.read().replace('https://www.alliancegenome.org/spell/sgd', 'http://spell.test'))
    write_release(os.path.join(root, 'raw', '9.9.0'))
    p = config.paths(root)
    build.build_instance(p, config.load(root), config.latest_release(p['raw']), log=lambda *a: None)
    return root


# A toy genome: chrI has ATG1 (plus strand, one intron), ACT1 (minus strand), a non-coding gene, a transposable
# element gene whose CDS names a parent the file lacks, and a pseudogene; chrmt has a mitochondrial gene
CHR_I = ('CCCCCCCCCC'            # 1-10
         'ATGAAATTT' 'GTATGT' 'GGGTAA'      # 11-31 ATG1: CDS 11-19, intron 20-25, CDS 26-31
         'CCCCC'                 # 32-36
         'TCACCACAT'             # 37-45 ACT1 on the minus strand: ATGTGGTGA
         'AAA')                  # 46-48 a non-coding gene
CHR_MT = 'ATGTGAATATAA'          # read with the yeast mitochondrial code: M W M stop
GENE_MODELS = ''.join('\t'.join(r) + '\n' for r in [
    ('##gff-version 3',),
    ('chrI', 'SGD', 'gene', '11', '31', '.', '+', '.', 'ID=YGL180W;Name=ATG1;curie=SGD:S1'),
    ('chrI', 'SGD', 'mRNA', '5', '35', '.', '+', '.', 'ID=YGL180W_id001;Parent=YGL180W'),
    ('chrI', 'SGD', 'CDS', '11', '19', '.', '+', '0', 'Parent=YGL180W_id001'),
    ('chrI', 'SGD', 'CDS', '26', '31', '.', '+', '0', 'Parent=YGL180W_id001'),
    ('chrI', 'SGD', 'gene', '37', '45', '.', '-', '.', 'ID=YFL039C;Name=ACT1;curie=SGD:S4'),
    ('chrI', 'SGD', 'mRNA', '37', '45', '.', '-', '.', 'ID=YFL039C_id001;Parent=YFL039C'),
    ('chrI', 'SGD', 'CDS', '37', '45', '.', '-', '0', 'Parent=YFL039C_id001'),
    ('chrI', 'SGD', 'ncRNA_gene', '46', '48', '.', '+', '.', 'ID=YBR160W;Name=CDC28;curie=SGD:S5'),
    ('chrI', 'SGD', 'transposable_element_gene', '1', '6', '.', '+', '.', 'ID=YFL037W;curie=SGD:S7'),
    ('chrI', 'SGD', 'CDS', '1', '6', '.', '+', '0', 'Parent=YFL037W_transposable_element'),
    ('chrI', 'SGD', 'pseudogene', '11', '16', '.', '+', '.', 'ID=YLR423C;curie=SGD:S3'),
    ('chrmt', 'SGD', 'gene', '1', '12', '.', '+', '.', 'ID=YBR009C;curie=SGD:S8'),
    ('chrmt', 'SGD', 'CDS', '1', '12', '.', '+', '0', 'Parent=YBR009C'),
])


# A toy W303 (one contig, named as in SGD's strain files): ATG1 without its intron at 3-14, ACT1 on the minus strand
# at 17-25, no TUB1; its genome follows ##FASTA, as in SGD's strain GFFs
W303_CONTIG = 'GG' + 'ATGAAATTTTAA' + 'CC' + 'TCACCACAT' + 'GG'
W303_GFF = ''.join('\t'.join(r) + '\n' for r in [
    ('##gff-version 3',),
    ('gi|1|gb|JRIU01000001.1|', 'SGD', 'contig', '1', '27', '.', '.', '.', 'ID=gi|1|gb|JRIU01000001.1'),
    ('gi|1|gb|JRIU01000001.1|', 'SGD', 'gene', '3', '14', '.', '+', '.', 'ID=YGL180W;Name=YGL180W;curie=SGD:S1'),
    ('gi|1|gb|JRIU01000001.1|', 'SGD', 'CDS', '3', '14', '.', '+', '0', 'Parent=YGL180W'),
    ('gi|1|gb|JRIU01000001.1|', 'SGD', 'gene', '17', '25', '.', '-', '.', 'ID=YFL039C;Name=YFL039C;curie=SGD:S4'),
    ('gi|1|gb|JRIU01000001.1|', 'SGD', 'CDS', '17', '25', '.', '-', '0', 'Parent=YFL039C')]) + \
    '##FASTA\n>gi|1|gb|JRIU01000001.1| Saccharomyces cerevisiae strain W303 scaffold-0\n' + \
    W303_CONTIG[:15] + '\n' + W303_CONTIG[15:] + '\n'


def write_extras(raw):
    """Small SGD extra files for the toy genes, with the manifest fetch_extras() writes."""
    d = os.path.join(raw, 'extras')
    os.makedirs(d, exist_ok=True)
    files = {
        'regulation': 'GCN4X\tYFL039C\tATG1\tYGL180W\tChIP\ttranscription factor\ttranscription\tpositive\t\tS288C\t'
                      'PMID:9\nACT1\tYFL039C\tATG13\tYPR185W\tChIP\ttranscription factor\ttranscription\t\t\t\tPMID:8\n'
                      'NOPE\tYXX000W\tATG1\tYGL180W\tChIP\t\t\t\t\t\tPMID:7\n',
        'complex': 'EBI-1\tCPX-1\tAtg1 complex\tATG1:ATG13\tS9\t\t\tATG1|ATG13|ATG17|CHEBI:1\t1|1|1|1\tPMID:1\n'
                   'EBI-2\tCPX-2\tTubulin\tTUB1:TUB2\tS10\t\t\tTUB1|TUB2\t1|1\tPMID:1\n',
        'pathway': 'actin pathway\tenzyme\t1.1.1.1\tACT1\tPMID:2\nactin pathway\tenzyme 2\t\tTUB1\tPMID:2\n'
                   'actin pathway\tenzyme 3\t\t\tPMID:2\n'
                   'an enzyme-only pathway\tenzyme 4\tEC:4.4.4.4\t\t\n',
        'domain': 'YGL180W\tX\t1\tPfam\tPF1\tkinase\t1\t10\t0\tT\tdate\tIPR000719\tProtein kinase domain\t\n'
                  'YBR160W\tX\t1\tPfam\tPF1\tkinase\t1\t10\t0\tT\tdate\tIPR000719\tProtein kinase domain\t\n'
                  'YBR160W\tX\t1\tMobiDBLite\tmobidb\tdisorder\t1\t10\t0\tT\tdate\t\t\t\n',
        'ptm': 'SGDID\tSystematic name\tGene name\nS1\tYGL180W\tATG1\tS\t20\tphosphorylated residue\tMOD:00046\t\t\t'
               'S288C\tPMID:3\n',
        'literature': 'PMID:4\tSmith (2000) A paper\tATG1\tYGL180W\tPrimary Literature|Reviews\tSGD:S1\n',
        'complementation': 'Systematic name\tGene name\nYBR160W\tCDC28\tCDK1\tHGNC:1722\tother complements yeast\t'
                           'PMID:5\tSGD\t\n',
        'protein_properties': 'ORF\tMw\tPI\nYGL180W\t101707.3\t6.61\n',
        # SGD_features.tab: id, type, qualifier, name, gene, alias, parent, ..., chromosome, start, stop, strand,
        # genetic position (cM)
        'features': 'S1\tORF\tVerified\tYGL180W\tATG1\t\tchromosome 1\t\t1\t11\t31\tW\t-5.5\n'
                    'S9\tCDS\t\t\t\t\tYGL180W\t\t1\t11\t19\tW\n'
                    'S4\tORF\tUncharacterized\tYFL039C\tACT1\t\tchromosome 1\t\t1\t45\t37\tC\t\n',
        # genetic_map.tab: experiment, PD, NPD, T, ..., then gene1 and gene2 (name, ORF, chromosome, position,
        # SGDID) and the reference; ATG1's position here is SGD_features.tab's, ACT1's only here
        'genetic_map': 'ACT1-atg1-1\t52\t0\t17\t\t\t12.3\t2.6\t\t\t\tACT1\tYFL039C\t1\t-20.0\tS4\tATG1\t'
                       'YGL180W\t1\t-5.5\tS1\tS9\n',
        # the 2-micron plasmid's GFF (SGD_features.tab leaves it out)
        'two_micron': '##gff-version 3\n2-micron\tSGD\tregion\t1\t6318\t.\t.\t.\tID=2-micron\n'
                      '2-micron\tSGD\tgene\t1\t9\t.\t+\t.\tID=R0010W;Name=R0010W;gene=FLP1\n'
                      '2-micron\tSGD\tCDS\t1\t9\t.\t+\t0\tParent=R0010W_mRNA;orf_classification=Verified\n',
        'goslim': 'YGL180W\tATG1\tS1\tP\tautophagy\tGO:0006914\tORF\nYPR185W\tATG13\tS2\tP\tautophagy\t'
                  'GO:0006914\tORF\nYFL039C\tACT1\tS4\tC\tother\t\tORF\n'
                  'CPX-1\tAtg1 complex\tS999\tP\tautophagy\tGO:0006914\tprotein complex\n',
        'chemical': 'YGL180W\tORF\tATG1\tS1\tPMID:1\tx\tnull\t\t\tsensitive\thydroxyurea (100mM) | caffeine\t\n'
                    'YBR160W\tORF\tCDC28\tS5\tPMID:1\tx\tnull\t\t\tsensitive\thydroxyurea\t\n',
        'coexpression': 'query_systematic\tquery_name\trank\tgene_systematic\tgene_name\tscore\n'
                        'YGL180W\tATG1\t1\tYPR185W\tATG13\t5.1\nYGL180W\tATG1\t2\tYLR423C\tATG17\t4.0\n'
                        'YGL180W\tATG1\t3\tYFL039C\tACT1\t1.0\nYPR185W\tATG13\t1\tYGL180W\tATG1\t5.1\n',
        # WormBase SimpleMine's source file (tab-separated, N.A. for no data, \\/ and \\; escaped)
        'simplemine': 'WormBase Gene ID\tPublic Name\tTranscript\tOperon\tWormPep\tTreeFam\tRefSeq_mRNA\t'
                      'RefSeq_protein\tRNAi Clone\tGenetic Map Position\tConcise Description\t'
                      'Expression Cluster Summary\n'
                      'SGD:S1\tATG1\tYGL180W.1, YGL180W.2\tCEOP9\tCE99\tTF105\tNM_1.3\tN.A.\tmv_YGL180W\t'
                      'VII -1.5 +\\/- 0.0\tx\tEnriched in neurons\\; and gut\n'
                      'SGD:S2\tATG13\tYPR185W.1\tCEOP9\tN.A.\tTF105\tN.A.\tNP_2.1\tN.A.\tN.A.\tx\tN.A.\n'
                      'WBGene0\tnope\tN.A.\tN.A.\tN.A.\tN.A.\tN.A.\tN.A.\tN.A.\tN.A.\tx\tN.A.\n',
        # the genome and gene models (test_sequences.py has what each gene's sequences should be)
        'genome': '>chrI toy\n' + CHR_I[:20].lower() + '\n' + CHR_I[20:] + '\n>chrmt\n' + CHR_MT + '\n',
        'gene_models': GENE_MODELS,
        'strain:W303': W303_GFF,
    }
    name = lambda kind: kind.replace(':', '_') + '.tab'      # noqa: E731  (as fetch_extras names them)
    for kind, text in files.items():
        with open(os.path.join(d, name(kind)), 'w') as fh:
            fh.write(text)
    with open(os.path.join(d, 'manifest.json'), 'w') as fh:
        json.dump({k: {'url': 'test://' + k, 'file': name(k), 'etag': '"1"'} for k in files}, fh)


@pytest.fixture
def instance_extras(tmp_path):
    root = str(tmp_path / 'sgdx')
    os.makedirs(os.path.join(root, 'raw'))
    with open(CONFIG) as src, open(os.path.join(root, 'mod.toml'), 'w') as dst:
        dst.write(src.read())
    write_release(os.path.join(root, 'raw', '9.9.0'))
    write_extras(os.path.join(root, 'raw'))
    p = config.paths(root)
    build.build_instance(p, config.load(root), config.latest_release(p['raw']), log=lambda *a: None)
    return root
