"""An instance directory per MOD:

    mod.toml         the MOD's settings (copied from configs/<mod>.toml by init)
    raw/<release>/   files downloaded from the Alliance release, with manifest.json
    builds/<stamp>/  gene_list.sqlite built from one release
    current          symlink to the build being served
"""
import os
import tomllib

REQUIRED = {'mod': ('key', 'name', 'title', 'species', 'taxon', 'gene_url'), 'ontologies': ('go',)}


def ontology_names(cfg):
    """[(kind, ontology name)] from [ontologies], where a kind can list several ontologies (FlyBase phenotypes
    use FBcv and FBbt)."""
    return [(kind, name) for kind, names in cfg['ontologies'].items()
            for name in (names if isinstance(names, list) else [names])]


def load(root):
    with open(os.path.join(root, 'mod.toml'), 'rb') as fh:
        cfg = tomllib.load(fh)
    for section, keys in REQUIRED.items():
        for key in keys:
            if key not in cfg.get(section, {}):
                raise ValueError('mod.toml needs [%s] %s' % (section, key))
    # the gene file: GENE (the Downloads page's name) or BGI (the FMS's, in older configs)
    if 'GENE' not in cfg.get('files', {}) and 'BGI' not in cfg.get('files', {}):
        raise ValueError('mod.toml needs [files] GENE')
    # GO annotations: the GO site's file ([extra_files] gaf) or the Alliance release's ([files] GAF)
    if 'GAF' not in cfg['files'] and 'gaf' not in cfg.get('extra_files', {}):
        raise ValueError('mod.toml needs [files] GAF or [extra_files] gaf')
    return cfg


def paths(root):
    return {'root': root, 'raw': os.path.join(root, 'raw'), 'builds': os.path.join(root, 'builds'),
            'current': os.path.join(root, 'current')}


def latest_release(raw_dir):
    """The raw/<release> directory with a manifest, newest release first (by version numbers)."""
    def version(name):
        return tuple(int(x) if x.isdigit() else 0 for x in name.split('.'))
    found = [d for d in os.listdir(raw_dir) if os.path.exists(os.path.join(raw_dir, d, 'manifest.json'))] \
        if os.path.isdir(raw_dir) else []
    return os.path.join(raw_dir, max(found, key=version)) if found else None
