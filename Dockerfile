# syntax=docker/dockerfile:1
# Gene List Explorer: one image serving every MOD. Data lives outside the image in /srv/gene-list/<mod>
# (mod.toml, raw/, builds/, current; see gene_list.config).
FROM python:3.13-slim

ARG AG_GRID_VERSION=36.3.0
ARG AG_GRID_SHA256=5fc8736cc0726dcd2e2901681180462fe4d1a519b31a2b4ab7268a97a52a3532

ENV PYTHONDONTWRITEBYTECODE=1 \
    PYTHONUNBUFFERED=1

# Graphviz draws GO Term Finder's GO trees
RUN apt-get update && apt-get install -y --no-install-recommends graphviz && rm -rf /var/lib/apt/lists/*

WORKDIR /app
COPY pyproject.toml README.md LICENSE ./
COPY src ./src
COPY configs ./configs
RUN pip install --no-cache-dir . \
    && python - <<'EOF'
# Serve AG Grid from the image instead of a CDN; the checksum pins the exact file.
import hashlib, os, sysconfig, urllib.request
version, expected = os.environ['AG_GRID_VERSION'], os.environ['AG_GRID_SHA256']
url = 'https://cdn.jsdelivr.net/npm/ag-grid-community@%s/dist/ag-grid-community.min.js' % version
data = urllib.request.urlopen(url, timeout=120).read()
if hashlib.sha256(data).hexdigest() != expected:
    raise SystemExit('AG Grid checksum mismatch for %s' % url)
target = os.path.join(sysconfig.get_paths()['purelib'], 'gene_list', 'static', 'vendor')
os.makedirs(target, exist_ok=True)
with open(os.path.join(target, 'ag-grid-community.min.js'), 'wb') as fh:
    fh.write(data)
EOF

RUN useradd --create-home --uid 1000 genelist
USER genelist

EXPOSE 8000
HEALTHCHECK --interval=30s --timeout=5s --start-period=60s --retries=3 \
    CMD [ "$GL_ONEOFF" = "1" ] || python -c "import urllib.request; urllib.request.urlopen('http://127.0.0.1:8000/', timeout=4)"
# Serves the MODs in GL_MODS, or every instance in /srv/gene-list that has a live build
CMD ["sh", "-c", "gene-list serve $(if [ -n \"$GL_MODS\" ]; then for m in $GL_MODS; do printf '/srv/gene-list/%s ' $m; done; else for d in /srv/gene-list/*/current; do printf '%s ' ${d%/current}; done; fi) --host 0.0.0.0 --port 8000"]
