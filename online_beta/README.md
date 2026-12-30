# VirusMAPPER closed online beta

A private page where three invited people can run VirusMAPPER on their own
reads without installing it. It wraps the command line tool and changes nothing
in the engine. To deploy, operate or remove it, read [RUNBOOK.md](RUNBOOK.md).

**Status: written and tested locally, not deployed.**

It is not for laboratory material. The laboratory's sequence data never leaves
the laboratory's computers (ADR-026), and the page says so above the upload
control. Everything `virusmapper/core/constraints.py` says about results applies
here, and the page takes its wording from that file.

## How a run travels

```
browser ─▶ Cloudflare Access ─▶ Cloudflare Worker ─▶ Lambda (api/) ─▶ Batch job (job/)
             invited e-mails       forwards only      checks the        runs the CLI,
             only                                     signed identity,  deletes the upload,
   │                                                  counts the run    writes results
   └────────── signed upload, size fixed ─────────▶ S3 ◀──────────────────────┘
```

| Folder | What it is |
| --- | --- |
| `web/` | The page: plain HTML, CSS and JavaScript, no build step |
| `api/` | The Lambda function that serves the page and the API. Standard library and `boto3` only |
| `job/` | The container image and the worker that wraps `virusmapper run` |
| `infra/` | CloudFormation templates and the function that stops everything |
| `cloudflare/` | The Worker that forwards requests |
| `scripts/` | Deploy, people, status, stop, start and teardown |

## The contract between the parts

### API, same origin as the page

Errors are `{"error": {"code": "...", "message": "a sentence for a person"}}`.
`POST` and `DELETE` need the header `X-VirusMAPPER: 1`, which another site
cannot send without permission.

| Request | Answer |
| --- | --- |
| `GET /api/session` | `{email, notices: {scope, detection_meaning, confidence_is, confirmation, no_performance_claim}, limits: {max_total_bytes, max_minutes}, usage: {used, limit, resets_on}}` |
| `POST /api/runs` with `{label, catalogue: "demo"\|"own", files: [{role: "r1"\|"r2"\|"reference", name, size}], not_lab_material: true}` | `201 {run, uploads: [{role, url, fields}]}`. Each upload is an S3 POST form: send every field, then `file` last. Counts one run against the month |
| `POST /api/runs/{id}/start` | `202 {run}`, once every file has arrived |
| `GET /api/runs` | `{runs: [run]}`, the caller's own, newest first, without `result` |
| `GET /api/runs/{id}` | `{run}`, with `result` and `downloads` when finished |
| `DELETE /api/runs/{id}` | `204`. Stops the job if it is waiting or running and deletes its files |

`run` is `{id, label, catalogue, created_at, state, message, files: [{role, name, size}],
result, downloads: [{name, size, url}]}`. Times are ISO 8601 UTC. `state` is
`uploading`, `queued`, `running`, `finished` or `failed`. `result` is the job's
`summary.json`, below.

`reference` is present exactly when `catalogue` is `own`: a FASTA or GenBank
file, plain or gzipped. `r2` is optional. The limit is on the sum of the files.

### S3

| Key | Written by | Removed by |
| --- | --- | --- |
| `uploads/{id}/{role}` | the browser | the job when it ends, whatever the outcome; `DELETE`; the lifecycle rule |
| `results/{id}/outcome.json` | the job, last | `DELETE`; the lifecycle rule |
| `results/{id}/summary.json`, `report.txt`, `results.zip` | the job, only on success | the same |

`outcome.json` is `{status: "finished"|"failed", message, seconds}`; `message` is
written for the person who submitted the run. `summary.json` is
`{run, catalogue, flags, viruses, viruses_total, report_text}`: the fields of the
tool's own results JSON, with `viruses` cut to the first 200 and `report_text`
the text report (cut at 200 kB).

### Environment

| Part | Variables |
| --- | --- |
| api | `BUCKET`, `TABLE`, `JOB_QUEUE`, `JOB_DEFINITION`, `ACCESS_TEAM_DOMAIN` (`name.cloudflareaccess.com`), `ACCESS_AUD`, `INVITED_EMAILS` (comma separated), `RUNS_PER_MONTH`, `MAX_TOTAL_BYTES`, `MAX_MINUTES` |
| job | `BUCKET`, `JOB_SPEC`, a JSON string `{id, catalogue, files: [{role, name}]}` |
| stop | `JOB_QUEUE`, `API_FUNCTION`, `BUCKET` |

The table is DynamoDB, one string key `pk` (`run#{id}` or `month#YYYY-MM`), with
`expires` as its time-to-live attribute.

## What holds the spending down

1. **A count.** Each run is counted before its files are accepted, and the
   monthly number of runs times the longest a run may take times the price of
   the machine is below the ceiling. This one needs no billing data.
2. **One job at a time**, with a time limit AWS enforces.
3. **An AWS budget with an action.** Below 20 dollars it attaches a deny policy to
   the API's role and calls the stop function, which cancels jobs, disables the
   queue, switches the API off and deletes uploads. Billing data arrives hours
   late, which is why it is set below the ceiling and is not the only control.
