"""gene-list: set up, update and serve Gene List Explorer instances.

    gene-list init ROOT --config configs/sgd.toml    create an instance directory
    gene-list fetch ROOT [--release 9.2.0]           download the release's files into raw/<release>/ and the
                                                     MOD's extra files ([extra_files]) into raw/extras/
    gene-list build ROOT [--release 9.2.0]           build from raw/<release>/ (default: newest) and serve it
    gene-list update ROOT [--force]                  fetch the current release and extra files; build if
                                                     either changed or the config names files not downloaded yet
    gene-list status ROOT                            the live build and its release
    gene-list rollback ROOT [BUILD]                  serve the previous (or given) build
    gene-list serve ROOT [ROOT...]                   serve the instances, one per MOD (/sgd/, /wb/)
"""
import argparse
import json
import os
import shutil
import sqlite3
import sys

from . import build as builder
from . import config, extras, fetch


def current_info(p):
    db = os.path.join(p['current'], 'gene_list.sqlite')
    if not os.path.exists(db):
        return None
    con = sqlite3.connect(db)
    try:
        info = dict(con.execute('SELECT key, value FROM build_info'))
    finally:
        con.close()
    info['build'] = os.path.basename(os.path.realpath(p['current']))
    return info


def cmd_init(args):
    os.makedirs(os.path.join(args.root, 'raw'), exist_ok=True)
    os.makedirs(os.path.join(args.root, 'builds'), exist_ok=True)
    target = os.path.join(args.root, 'mod.toml')
    if os.path.exists(target):
        print('%s exists; not overwritten' % target)
    else:
        shutil.copy(args.config, target)
        print('created %s' % args.root)
    return 0


def _release_dir(p, release):
    if release:
        d = os.path.join(p['raw'], release)
        return d if os.path.exists(os.path.join(d, 'manifest.json')) else None
    return config.latest_release(p['raw'])


def cmd_fetch(args):
    cfg, p = config.load(args.root), config.paths(args.root)
    d = fetch.fetch(p['raw'], cfg, args.release)
    print('fetched %s' % d)
    if cfg.get('extra_files') or cfg.get('strains'):
        extras.fetch_extras(p['raw'], cfg, release=os.path.basename(d))
        print('fetched the extra files')
    return 0


def cmd_build(args):
    cfg, p = config.load(args.root), config.paths(args.root)
    d = _release_dir(p, args.release)
    if not d:
        print('no downloaded release in %s; run fetch first' % p['raw'])
        return 1
    print('building %s from %s' % (cfg['mod']['key'], d))
    stamp = builder.build_instance(p, cfg, d, keep=args.keep)
    print('build %s is live' % stamp)
    return 0


def missing_files(p, cfg, release):
    """Release files the config names that raw/<release>/ does not have yet (a file newly added to the config)."""
    path = os.path.join(p['raw'], release, 'manifest.json')
    have = set(json.load(open(path))['files']) if os.path.exists(path) else set()
    return sorted({key for key, _, _ in fetch.wanted(cfg)} - have)


def cmd_update(args):
    cfg, p = config.load(args.root), config.paths(args.root)
    release = fetch.current_release()
    info = current_info(p)
    # the GO site's files are taken again only for a new Alliance release (or --force), so GO stays in step with it
    new_release = not info or info.get('release') != release
    hold = () if new_release or args.force else tuple(extras.GO_KINDS)
    _, extras_changed = extras.fetch_extras(p['raw'], cfg, hold=hold, release=release) \
        if (cfg.get('extra_files') or cfg.get('strains')) else (None, False)
    if info and info.get('release') == release and not extras_changed and not args.force \
            and not missing_files(p, cfg, release):
        print('already built from release %s and the current extra files' % release)
        return 0
    d = fetch.fetch(p['raw'], cfg, release)
    stamp = builder.build_instance(p, cfg, d, keep=args.keep)
    print('build %s from release %s is live%s' % (stamp, release, ' (extra files changed)' if extras_changed else ''))
    return 0


def cmd_status(args):
    p = config.paths(args.root)
    info = current_info(p)
    if not info:
        print('no live build')
        return 1
    print('live build %s: release %s, built %s' % (info['build'], info['release'], info['built']))
    for b in builder.list_builds(p['builds']):
        print('  %s%s' % (b, '  LIVE' if b == info['build'] else ''))
    return 0


def cmd_rollback(args):
    p = config.paths(args.root)
    builds = builder.list_builds(p['builds'])
    live = os.path.basename(os.path.realpath(p['current']))
    if args.build:
        target = args.build if args.build in builds else None
    else:
        older = [b for b in builds if b < live]
        target = older[-1] if older else None
    if not target:
        print('no build to roll back to (builds: %s)' % ', '.join(builds))
        return 1
    builder.switch(p, target)
    print('serving %s; restart the app' % target)
    return 0


def cmd_serve(args):
    import uvicorn
    from . import api
    app = api.create_app(args.roots)
    uvicorn.run(app, host=args.host, port=args.port, proxy_headers=True, forwarded_allow_ips='*')
    # Exit without freeing the loaded species one object at a time (about 17 s for all nine, past docker's 10 s
    # stop limit, so every restart waited to be killed); the app only reads its data, so nothing is left to write
    sys.stdout.flush()
    sys.stderr.flush()
    os._exit(0)


def main(argv=None):
    ap = argparse.ArgumentParser(prog='gene-list', description=__doc__, formatter_class=argparse.RawTextHelpFormatter)
    sub = ap.add_subparsers(dest='cmd', required=True)
    s = sub.add_parser('init')
    s.add_argument('root')
    s.add_argument('--config', required=True)
    for name in ('fetch', 'build'):
        s = sub.add_parser(name)
        s.add_argument('root')
        s.add_argument('--release')
        s.add_argument('--keep', type=int, default=3)
    s = sub.add_parser('update')
    s.add_argument('root')
    s.add_argument('--force', action='store_true')
    s.add_argument('--keep', type=int, default=3)
    s = sub.add_parser('status')
    s.add_argument('root')
    s = sub.add_parser('rollback')
    s.add_argument('root')
    s.add_argument('build', nargs='?')
    s = sub.add_parser('serve')
    s.add_argument('roots', nargs='+')
    s.add_argument('--host', default='127.0.0.1')
    s.add_argument('--port', type=int, default=8000)
    args = ap.parse_args(argv)
    return {'init': cmd_init, 'fetch': cmd_fetch, 'build': cmd_build, 'update': cmd_update, 'status': cmd_status,
            'rollback': cmd_rollback, 'serve': cmd_serve}[args.cmd](args)


if __name__ == '__main__':
    sys.exit(main())
