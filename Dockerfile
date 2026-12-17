# syntax=docker/dockerfile:1
# Gene List Explorer: one image serving every MOD. Data lives outside the image in /srv/gene-list/<mod>
# (mod.toml, raw/, builds/, current; see gene_list.config).

# Wheels for the package and its dependencies. primer3-py has no Linux ARM wheel (the Alliance server is Graviton),
# so it is compiled here, where a C compiler is; the image below gets only the wheels
FROM python:3.13-slim AS wheels
RUN apt-get update && apt-get install -y --no-install-recommends build-essential && rm -rf /var/lib/apt/lists/*
WORKDIR /build
COPY pyproject.toml README.md LICENSE ./
COPY src ./src
RUN pip wheel --no-cache-dir --wheel-dir /wheels .

FROM python:3.13-slim

# Clustal Omega, for strain alignments (gene_list.alignment): Debian's 1.2.4, the version SGD aligned with
RUN apt-get update && apt-get install -y --no-install-recommends clustalo && rm -rf /var/lib/apt/lists/*

ARG AG_GRID_VERSION=36.3.0
ARG AG_GRID_SHA256=5fc8736cc0726dcd2e2901681180462fe4d1a519b31a2b4ab7268a97a52a3532

ENV PYTHONDONTWRITEBYTECODE=1 \
    PYTHONUNBUFFERED=1

WORKDIR /app
COPY pyproject.toml README.md LICENSE ./
COPY src ./src
COPY configs ./configs
COPY --from=wheels /wheels /wheels
RUN pip install --no-cache-dir --no-index --find-links /wheels agr-gene-list && rm -rf /wheels \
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
# Serves the MODs in GL_MODS, or every instance in /srv/gene-list that has a live build. exec: the server (not sh)
# gets docker's stop signal, so a restart takes about a second instead of being killed after 10 s
CMD ["sh", "-c", "exec gene-list serve $(if [ -n \"$GL_MODS\" ]; then for m in $GL_MODS; do printf '/srv/gene-list/%s ' $m; done; else for d in /srv/gene-list/*/current; do printf '%s ' ${d%/current}; done; fi) --host 0.0.0.0 --port 8000"]
