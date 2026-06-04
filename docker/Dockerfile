ARG SCANPY_IMAGE=ghcr.io/taffish/scanpy:1.12.1-r1
FROM ${SCANPY_IMAGE}

COPY docker/scrnaseq_python_cli.py /opt/scrnaseq-python/bin/scrnaseq_python_cli.py
COPY docker/scrnaseq_python_smoke.py /opt/scrnaseq-python/share/testdata/scrnaseq_python_smoke.py

RUN set -eux; \
    chmod +x /opt/scrnaseq-python/bin/scrnaseq_python_cli.py /opt/scrnaseq-python/share/testdata/scrnaseq_python_smoke.py; \
    for cmd in \
      scrnaseq-python-import \
      scrnaseq-python-qc \
      scrnaseq-python-filter \
      scrnaseq-python-analysis \
      scrnaseq-python-marker \
      scrnaseq-python-annotate \
      scrnaseq-python-summarize \
      scrnaseq-python-versions; \
    do \
      ln -sf /opt/scrnaseq-python/bin/scrnaseq_python_cli.py /usr/local/bin/"${cmd}"; \
    done; \
    scrnaseq-python-versions --tsv | grep -F 'scrnaseq-python' | grep -F '0.1.0' >/dev/null; \
    scrnaseq-python-versions --tsv | grep -F 'scanpy' | grep -F '1.12.1' >/dev/null; \
    scrnaseq-python-import --help >/dev/null; \
    scrnaseq-python-qc --help >/dev/null; \
    scrnaseq-python-filter --help >/dev/null; \
    scrnaseq-python-analysis --help >/dev/null; \
    scrnaseq-python-marker --help >/dev/null; \
    scrnaseq-python-annotate --help >/dev/null; \
    scrnaseq-python-summarize --help >/dev/null; \
    tmp=/tmp/taf-scrnaseq-python-build-smoke; \
    rm -rf "${tmp}"; \
    python /opt/scrnaseq-python/share/testdata/scrnaseq_python_smoke.py "${tmp}"; \
    test -s "${tmp}/analysis/adata.processed.h5ad"; \
    test -s "${tmp}/marker/markers/cluster_markers.tsv"; \
    test -s "${tmp}/annotation/annotation/cluster_annotation.tsv"; \
    rm -rf "${tmp}"

WORKDIR /root

ENV SCRNASEQ_PYTHON_HOME=/opt/scrnaseq-python
ENV SCRNASEQ_PYTHON_TESTDATA=/opt/scrnaseq-python/share/testdata
ENV TAFFISH_ENV=TAFFISH
ENV TAFFISH_NAME=scrnaseq-python
