# VirusMAPPER 2.0 — NCBI Client and Database Build (Phase 2)

**Status:** draft for review. **Date:** 2026-12-30. **Branch:** `dev`.
Design only. No client has been written, no database has been built, and no NCBI request has been
made from this session.

Today the application never contacts NCBI at all: the database arrives as a manual Google Drive
download, last refreshed June 2020. The only NCBI code in the repository is
`scripts/make_pvy_pvx_demo.py`, and it violates E-utilities etiquette on every count — no
`api_key`, no `tool`, no `email`, no throttle, no retry, no cache, no checksum, and a bare
`urllib.request.urlopen` that dies on the first 429 (`docs/project/AUDIT_REPORT.md` §3.2).

## 1. Etiquette the client enforces

Per NCBI's current published guidance:

| Rule | Implementation |
| --- | --- |
| 3 requests/second per IP without an API key, 10 with one, **per service** | A token-bucket limiter keyed by service (`eutils`, `datasets`), sized 3 or 10 by whether a key is present. Never a global bucket — the limits are per service, so one shared bucket would needlessly halve throughput |
| `tool` and `email` on every request | Set from config on every call. `tool` is `virusmapper`. `email` comes from the user's config and is **never** hardcoded to a developer's address |
| API key never in the repository | Read from `VIRUSMAPPER_NCBI_API_KEY` or the user config file, in that order. Never a committed default, never logged, never written to the manifest — the manifest records only `api_key_used: true\|false` |
| Large jobs off-peak | `db build` warns when started during US Eastern business hours and offers `--off-peak` to defer |
| Batch limits: ESearch ≤100,000 UIDs, EFetch/ESummary ≤10,000 records | Paginated with `retstart`/`retmax`; EPost plus the History server for large ID sets; POST for long ID lists |
| Backoff | Exponential with full jitter, honouring `Retry-After`, on 429/500/502/503/504 and on the `{"error":"API rate limit exceeded"}` body NCBI returns with a 200. Five attempts, then fail with the accession list that did not complete |

On backoff specifically: **NCBI publishes no required algorithm.** Exponential-with-jitter is an
engineering choice, and it is recorded as such in `docs/project/DECISIONS.md` rather than attributed to NCBI.

## 2. Cache

A content-addressed cache under the OS data directory, never under the install directory
(`docs/project/AUDIT_REPORT.md` §3.3 — the install directory is read-only in every packaged build).

- Key: `sha256(service + endpoint + sorted query parameters, excluding api_key)`.
- Each entry stores the response body, its `sha256`, the request parameters, the fetch time and
  any `ETag`.
- A sequence is accepted only when its recomputed `sha256` matches what was stored. A truncated
  body — today parsed as if complete — fails instead.
- `--refresh` bypasses reads but still writes; `--offline` forbids network access entirely and
  fails loudly if something is missing, so a run can be reproduced on an air-gapped machine.
- Cache hits, throttle waits and retries are counted into `run_manifest.json`.

## 3. Interface

```
virusmapper db build    --scope solanaceae-co --out <dir> [--sources refseq,genbank] [--off-peak]
virusmapper db update   <dir>          # re-runs the recorded queries, bumps the version
virusmapper db verify   <dir>          # checksums the catalogue, FASTA and BLAST index
virusmapper db list                    # installed catalogues, versions, build dates, staleness
virusmapper db install  <path|url>     # a user's own FASTA or BLAST index  <- bring-your-own-DB
virusmapper db info     <dir>          # prints catalogue.json
```

`db build` is a separate, resumable command and never part of `run`. That is the "modular DB build
script, no huge bundled database" default from the intake form: a release carries the application,
the aligners and the test data; the catalogue is either built locally by this command or fetched as
a versioned, checksummed release asset.

### Stages

1. **Resolve scope** → a taxon list from NCBI Taxonomy, cached. For v1: plant-infecting viruses of
   Solanaceae hosts, Colombia-weighted.
2. **Search** → E-utilities ESearch per taxon, RefSeq first, then curated GenBank. Every query
   string is stored verbatim in `catalogue.json.source_queries` so a rebuild is reproducible and a
   reviewer can see exactly what was asked for.
3. **Fetch** → EFetch in batches, or the Datasets v2 REST API for assembly-level records. Each
   record is checksummed on arrival.
4. **Annotate** → map to ICTV species and record the MSL version (currently **MSL41**, announced
   20 March 2026). Attach host and vector metadata with NCBI taxids. Taxonomy fields without an
   MSL pin are rejected, because ICTV renames species with each release.
5. **Curate** → deduplicate, mask, and record every inclusion decision in
   `curation.included_because`. **This stage requires a human.** It is where the curated-GenBank
   half of the intake decision actually happens, and it is not automatable. Masking follows the
   PVDP paper's method, **WindowMasker followed by DustMasker**, which the paper applies to the
   potato host genome; whether it was also applied to the virus database is one of the open
   questions. For a host database the paper's own choice, SolTub_3.0 (`GCF_000226075.1`) plus
   mitogenomes, is the documented starting point for potato.
6. **Index** → `makeblastdb`, then checksum every index file into `catalogue.json`.
7. **Verify** → reconcile the index against the catalogue and fail on any mismatch.

## 4. Optional GPU

Per the intake form, GPU is a helper and never a requirement. Scope: an optional
alignment/classification backend selected with `--accel gpu`, which falls back to CPU with a
warning if no device is found. The default stays CPU, every published default threshold is
measured on CPU, and the manifest records `gpu_used`. No GPU-only code path, no GPU-only result.

## 5. What this does not do

- No NCBI BLAST URL API. Remote BLAST has its own etiquette (one contact per 10 seconds) and would
  send the user's sequences to a third party, which defeats the offline premise that is
  VirusMAPPER's main advantage over the cloud tools. All alignment stays local.
- No telemetry. The client contacts NCBI and nothing else.
- No submission of user data anywhere, ever.

## 6. Blocked from this session

**This environment cannot reach `eutils.ncbi.nlm.nih.gov`** — the proxy refuses it with HTTP 403.
So the client can be designed and written here, but it cannot be run, and **no accession in any
Phase 2 document has been verified against NCBI**. Verifying the v1 accession list and
exercising the client against the live service has to happen either on a machine with NCBI access
or after the host is allowed for this environment.
