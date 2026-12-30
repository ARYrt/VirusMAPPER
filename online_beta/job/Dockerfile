# syntax=docker/dockerfile:1
# The job image: VirusMAPPER's command line tool and the worker that feeds it.
# Build from the repository root:
#   docker build --platform linux/amd64 -f online_beta/job/Dockerfile -t virusmapper-beta .
#
# Ubuntu carries BLAST+, Python and boto3 as signed packages, so nothing is
# fetched from anywhere else and rebuilding the image is what patches it.
ARG BASE=public.ecr.aws/ubuntu/ubuntu:24.04
FROM ${BASE}

RUN apt-get update \
 && apt-get install -y --no-install-recommends ca-certificates ncbi-blast+ python3 python3-boto3 \
 && rm -rf /var/lib/apt/lists/* \
 && useradd --system --uid 10001 --home-dir /work --create-home worker

ENV PYTHONPATH=/app PYTHONDONTWRITEBYTECODE=1 PYTHONUNBUFFERED=1 \
    BLAST_USAGE_REPORT=false VIRUSMAPPER_HOME=/work/home TMPDIR=/work

WORKDIR /app
COPY virusmapper ./virusmapper
COPY testdata/catalogue ./testdata/catalogue
COPY online_beta/job/worker.py ./worker.py

# The index is built by the BLAST+ that will read it (ADR-022). `doctor` runs
# the tools rather than looking for them, so a broken image fails to build.
RUN python3 -m virusmapper db index testdata/catalogue \
 && python3 -m virusmapper doctor --db testdata/catalogue \
 && rm -rf /work/* && chown worker /work

USER worker
CMD ["python3", "/app/worker.py"]
