# Annex to the proposal — a hosted service on actuallysmart.dev

**Status: a proposal. Nothing in this document has been built.**

> ### Precondition: the teachers' approval
>
> **Nothing goes live at `actuallysmart.dev/virusmapper` until Pablo Gutiérrez
> and Mauricio Marín have both approved it.** No page that accepts reads, no
> bucket, no instance or job, no DNS record for that path.
>
> This is a precondition of everything below, not a step inside it. Approval of
> the installed tool is not approval of the hosted page: they are asked
> separately, in [`PROPOSAL.md`](PROPOSAL.md) under "What is being asked", and
> the decision is recorded as ADR-021 in [`DECISIONS.md`](DECISIONS.md). If the
> answer is no, this annex closes unbuilt and nothing else in the project
> changes.
>
> The project's public description page on GitHub Pages is a different thing:
> it describes the proposal, runs nothing and accepts no data.

This annex answers a question raised while Phase 4 was in progress: whether the
lab could run VirusMAPPER from a web page instead of only on each lab machine,
and whether the lab computers could reach that service. Those are the same
question and are answered together here.

It also answers the cost question, because the only version of this worth
proposing is one that costs a few dollars a month and cannot quietly become
more.

---

## 1. What this is not

**The installed offline tool stays the primary product.** Everything in Phase 4
— the portable download for three operating systems, the bundled test files,
the three walkthroughs — exists because a tool for a laboratory bench has to work on a lab
machine with no internet, on the day it is needed. A hosted service does not
replace that and is not allowed to become the thing that gets maintained while
the installed version rots.

The hosted service is for one thing: letting somebody try the tool, or run an
occasional sample, without installing anything. That is a real convenience and
it is worth a few dollars a month. It is not a platform.

## 2. The thing that is not a technical decision

Using a hosted service means sequence data leaves lab computers.

That is a decision for Pablo and Mauricio, not a detail of the design. Reads
from a sample are data about a specific grower's field, sometimes before that
grower knows what is in it, and sometimes regarding an organism with regulatory
consequences. Where that data sits, who could in principle read it, and under
whose name the account stands, are questions about the lab's obligations, not
about AWS.

Nothing below should be read as assuming the answer is yes. The retention rule
in section 6 exists because the right design reduces what is at stake either
way, not because it settles the question.

If the answer is no, the installed tool already does everything the lab needs
and this annex can be closed.

## 3. What already exists

This is not standing up infrastructure from nothing. Already in place:

- **actuallysmart.dev**, a working site, which is where the tool page would go.
- **An AWS account**, already used, already tiered: current work in S3, older
  material in Glacier.
- **Cloudflare**, which already provides DNS, TLS, caching and the protection
  in front of the site.

So Cloudflare is the front door and it is already paid for. The incremental
cost of this proposal is **one instance and the storage for one reference
database**, and nothing else.

## 4. The shape

```
 Browser                Cloudflare            AWS
 ───────                ──────────            ───
 upload FASTQ  ──────▶  actuallysmart.dev
                        (existing site,  ──▶  pre-signed PUT
                         Worker or Pages)     straight to S3
                                                   │
                                                   ▼
                                           S3 jobs/ prefix
                                                   │
                                      S3 event ──▶ Lambda
                                                   │  starts the instance
                                                   ▼  if it is stopped
                                            EC2 (stopped by default)
                                                   │  polls jobs/, runs,
                                                   │  writes results/,
                                                   ▼  stops itself when idle
                                           S3 results/ prefix
                                                   │
 download  ◀────────────────────────────── pre-signed GET
```

Four things to notice about this shape, because they are the whole design:

**The instance has no inbound address.** The browser never talks to it.
Uploads go to S3 through a pre-signed URL; the instance polls S3. So there is
no Elastic IP to pay for, no security group open to the internet, and nothing
to attack. This is the single largest saving and the single largest reduction
in risk.

**The queue is S3.** A prefix of objects is a queue when the job rate is a
handful a day. SQS would be more correct and is also free at this volume, but
it is another moving part; S3 is already there.

**Lambda is the only always-on component**, and at a handful of invocations a
month it is inside the perpetual free tier of 1,000,000 requests.

**The instance stops itself.** Not a schedule that might miss, not a human
remembering: the last thing the worker does after draining the queue is call
`stop-instances` on itself. A separate CloudWatch alarm stops it if CPU stays
near zero for 30 minutes, in case the worker died before it got there. Two
mechanisms, because the failure this design cannot tolerate is an instance
left running.

## 5. What it costs

All prices are US East (N. Virginia) list prices. The lab is in Colombia, and
the nearest region, São Paulo, is **50 to 60 percent more expensive** for
compute. Latency does not matter here — a job takes minutes and the uploads are
small — so us-east-1 is the right choice and the saving is real.

### Compute

| Instance | vCPU | RAM | us-east-1 | sa-east-1 |
| --- | --- | --- | --- | --- |
| `t4g.medium` | 2 | 4 GiB | $0.0336/h | $0.0536/h |
| `c7g.xlarge` | 4 | 8 GiB | $0.145/h | $0.2222/h |

`c7g.xlarge` is the one to use. dc-megablast is CPU-bound and four cores
roughly halve the wall time against two, so the more expensive instance is
*cheaper per job* — it is billed per second and finishes sooner. `t4g.medium`
is a burstable instance and a sustained BLAST search is exactly the workload
that exhausts its CPU credits partway through.

### Storage

| What | Rate | Size | Monthly |
| --- | --- | --- | --- |
| EBS `gp3` root + reference database | $0.08/GB-month | 20 GB | **$1.60** |
| S3 for uploads and results, wiped daily | $0.023/GB-month | under 1 GB at any time | **under $0.05** |

The EBS volume is billed while the instance is **stopped**, because the disk
still exists. That is the floor, and it is almost all of the floor.

A public IPv4 address, if one were held, would cost $0.005/hour — **$3.65 a
month** — billed whether or not the instance runs. The design in section 4 does
not need one, which is why it does not have one.

### Two usage patterns, costed

Assume 30 runs a month, which is more than a lab doing mostly molecular work
will submit, and about 15 minutes of billed instance time per run once boot and
shutdown are counted.

| | On-demand start | Daily one-hour window |
| --- | --- | --- |
| Instance hours | 7.5 | 30 |
| Compute | $1.09 | $4.35 |
| Storage floor | $1.65 | $1.65 |
| Lambda, requests, transfer | ~$0 | ~$0 |
| **Total** | **≈ $2.75/month** | **≈ $6.00/month** |

**On-demand start wins**, and it wins by more the fewer runs there are. A daily
window only pays off if the queue is long enough that one boot amortises over
many jobs, which at a handful of runs a day it is not. It also makes the worst
case worse: a sample submitted at 09:05 waits until the next day's window.

So: **on-demand, no schedule.** Roughly **three dollars a month**, and about
**$1.65 of that is the floor** that is paid whether anyone uses it or not.

If nobody uses it for three months, it costs about five dollars in total. That
is the property worth having.

### The ceiling

AWS has **no hard spending cap**. Anybody who tells you otherwise is thinking
of a different provider. What exists:

1. **AWS Budgets**, with an alarm at a figure you choose — $10 a month is
   generous here and would mean something had gone wrong. The first two
   action-enabled budgets are free.
2. **A budget action**, which is the closest thing to a cap: when the budget is
   breached, AWS automatically stops the instance and attaches a deny policy to
   the role that can start it. That turns the service off rather than letting
   the bill run.
3. **A maximum runtime on the worker itself.** The instance stops itself after
   a fixed wall-clock limit — two hours — regardless of what the queue looks
   like. A pathological job cannot run for a week.

Set all three. Points 1 and 2 catch a mistake in the orchestration; point 3
catches a mistake in a job.


## 5a. The trial: a 200 dollar total cap, to measure before committing

The plan is to spend **200 US dollars as an initial trial**, measure what this
actually costs, then set a monthly budget from the data rather than from the
estimates above. That is the right way round, and this section is written so
that the trial produces the numbers the decision needs.

### What 200 dollars buys

At the estimate in section 5 — about **$3 a month** under light use — 200
dollars funds the service for roughly **five years**. That is not a useful way
to spend it, and it is worth saying plainly: **this workload is small enough
that 200 dollars is a large over-provision**, and the most likely outcome of the
trial is a monthly budget of five or ten dollars.

So the trial is not "spend the 200". It is "put 200 behind it so that a mistake
during setup cannot hurt, and find out what the real monthly figure is".

A sensible shape:

| | Figure |
| --- | --- |
| Total trial cap | **$200** |
| Trial length | **3 months** |
| Per-month alarm during the trial | **$25** |
| Expected actual spend over 3 months | **$9 to $20** |
| Headroom for setup mistakes | about $180 |

$25 a month is deliberately far above the estimate. During a trial the alarm's
job is to catch a mistake — an instance left running, a wrong instance type, a
forgotten resource — not to catch normal use. An instance left running
continuously is the main risk, and `c7g.xlarge` at $0.145/hour is **$105 a
month** if it never stops, so a $25 alarm fires within about a week of that
happening while a $10 alarm would fire in three days. Either catches it long
before the 200 is gone.

### What to measure during the trial

These are the figures the monthly budget should be based on, and none of them
can be estimated reliably from here:

1. **Billed instance seconds per run**, including boot and shutdown. The
   estimate above assumes 15 minutes. If it is 25, the compute line nearly
   doubles — which still leaves it under two dollars a month, but it is the
   number that scales with use.
2. **Runs actually submitted per month.** This is the single largest unknown.
   The estimate assumes 30, which is probably generous for a lab doing mostly
   molecular work. If it turns out to be 3, the service costs its floor and
   nothing more. If it turns out to be 300, the design in section 4 still holds
   but a second instance becomes worth considering.
3. **Wall time from submit to result**, against the 3 to 12 minutes predicted in
   section 8. If it is much worse, the cause is almost certainly boot time, and
   the fix is a smaller AMI rather than a bigger instance.
4. **Whether `c7g.xlarge` is the right size.** Measure one representative run on
   `c7g.xlarge` and on `c7g.2xlarge`. Because billing is per second, the larger
   instance is cheaper per job if it is more than twice as fast, and more
   expensive if it is not. dc-megablast parallelises well, so this is worth
   actually measuring rather than assuming.
5. **The database volume's real size.** The floor is almost entirely this. 20 GB
   is a guess; a RefSeq plant virus database plus the index is likely smaller,
   and a database with a host genome in it is much larger.
6. **Data transfer out.** Expected to be negligible, since results are
   kilobytes, but it is the line that surprises people and it should be looked
   at once rather than assumed.

### The alarms and caps that stop a trial overrunning

Set all of these **before the first instance starts**, not after:

| Control | Setting | Catches |
| --- | --- | --- |
| AWS Budget, monthly, with an action | $25, action: stop the instance and deny the start role | a runaway month |
| AWS Budget, total, alert only | $200 across the trial | the trial itself overrunning |
| CloudWatch alarm on instance CPU | under 5% for 30 minutes → stop | a worker that died before stopping itself |
| Worker hard runtime limit | 2 hours, self-imposed | a pathological job |
| A calendar reminder | end of month 3 | the trial quietly becoming permanent |

The first two are both needed and they do different things: the monthly one
*acts*, the total one only *tells you*, because an action on a total budget
would turn the service off permanently at an arbitrary moment. The last one is
not a technical control and is the one most likely to be skipped. A trial with
no end date is a subscription.

Note that AWS has **no hard spending cap** (section 5). A budget action is the
closest thing, and it acts after the spend, not before it. That is why the
per-month alarm is set where a mistake trips it in days rather than weeks.

### What keeps costing money after the trial, even if nothing runs

If the trial ends and the service is left in place but unused:

| Resource | Monthly | Notes |
| --- | --- | --- |
| EBS volume, instance stopped | **$1.60** at 20 GB | billed because the disk still exists |
| AMI / EBS snapshots | **$0.05/GB-month** | an AMI is easy to build and easy to forget. Several versions add up |
| S3, with the 24-hour lifecycle | under **$0.05** | nothing accumulates |
| Public IPv4, **if one was ever attached** | **$3.65** | the design in section 4 needs none. If one gets attached during debugging, release it |
| Lambda, Budgets, Cloudflare | **$0** | free tier / already paid for |

So the honest floor is **about $1.65 a month**, and it is almost all the EBS
volume. If the trial ends in a decision not to proceed, the things to actually
delete are the **volume**, the **AMI and its snapshots**, and any **Elastic IP**
that got attached along the way — in that order of cost. Terminating the
instance alone does not stop the EBS and snapshot charges, which is the usual
way a shut-down project keeps billing.

## 5b. Would another AWS service do this better?

Short answer: **probably yes. Pay per job instead of keeping a machine.** This
section compares the design above with two alternatives, in plain terms, and
recommends one. It changes how the job is run. It changes nothing about the
precondition at the top of this annex, the retention rule or the caps.

### The three ways to run one sample

**A. A machine that is switched off until needed** — the design in section 4.
You own a small server. It is off, a sample arrives, it boots, runs, and
switches itself off. You pay for its disk every hour of the month, on or off.

**B. A job that exists only while it runs** — AWS Batch on Fargate. There is no
server of yours at all. The tool and the reference database are packed into one
container image, kept in AWS's image store (ECR). When a sample arrives, a small
function asks Batch to run that image once; AWS finds a machine, runs it,
bills by the second, and the machine is gone when the program exits. Batch
itself is free. You pay for the seconds of CPU and memory, and a few cents to
store the image.

**C. A function only** — AWS Lambda running the whole search. The simplest
thing there is: no queue, no machine, no container service. But a function has
a hard time limit, and at that limit AWS kills it.

### Side by side

At the light use assumed in section 5: 30 samples a month, about 15 minutes of
billed time each, four CPU cores and 8 GB of memory, us-east-1.

| | A. Stop-and-start machine | B. Batch on Fargate | C. Function only |
| --- | --- | --- | --- |
| What you keep when idle | a 20 GB disk | a container image | a container image |
| **Cost when nothing runs** | **≈ $1.65/month** | **≈ $0.10/month** | **≈ $0.10/month** |
| Compute for 30 runs | $1.09 | $1.19 | $0 inside Lambda's free allowance |
| **Total, light use** | **≈ $2.75/month** | **≈ $1.30/month** | **≈ $0.10/month** |
| Longest a job may run | no limit | no limit; you set one | **30 minutes, then killed** |
| Can it be left running by accident | yes — the risk section 4 guards twice | no: it ends when the program ends | no |
| Software you must keep patched | a whole operating system image | one container image | one container image |
| Moving parts | function, instance, self-stop, CPU alarm | function, Batch queue, job definition | function |

How the Fargate figure is reached: Linux on ARM is $0.0000089944 per vCPU per
second and $0.0000009889 per GB per second, so four cores and 8 GB cost about
$0.158 an hour, against $0.145 for the `c7g.xlarge`. Thirty runs of 15 minutes
are 7.5 hours: **$1.19**. A job needs a public address while it runs so that it
can fetch its image, at $0.005 an hour: **$0.04**. The image, around half a
gigabyte, costs $0.10 per GB-month to store: **$0.05**. S3 is as before. The
compute is a few cents dearer than the instance. The saving is the disk, which
is the one charge in design A that never stops.

### Does a run fit inside a function?

In size, yes. In time, nobody knows yet, and that is what rules it out for now.

- **Size is not the problem.** A function can be a container image of up to
  10 GB, with up to 10 GB of memory and 10 GB of scratch disk. The thesis test
  database is 112.5 million bases, about 30 MB as a BLAST database. Even with
  the potato host database beside it, around 180 MB, the image is a small
  fraction of the limit.
- **Time is the problem.** AWS's quota page gives a function's maximum run time
  as 30 minutes (it was 15 for many years). The only timing measured for this
  tool is on simulated test files of a few thousand reads, which finish in
  seconds. A real sequencing library is millions of reads, and how long
  dc-megablast takes on one, on four cores, has not been measured. A job that
  needs 31 minutes on a function is killed and returns nothing, and it is
  billed for the 30.
- So a function is the cheapest option and the wrong one to commit to today.
  If the trial shows that real samples finish in well under ten minutes, it
  becomes the right one, and moving from B to C is small: it is the same
  container image.

### Recommendation

**Run each sample as a Batch job on Fargate (option B), on ARM, four cores and
8 GB.** One recommendation, for four reasons:

1. **It cannot be left running.** The failure this annex worries about most is a
   machine that stays on. With B there is no machine to leave on: billing stops
   when the program exits, by construction rather than by two safety
   mechanisms.
2. **The idle cost falls from about $1.65 to about ten cents a month.** For a
   service that will sit unused most days, the idle cost is most of the bill.
3. **No time limit to guess at.** A job may take five minutes or fifty. You set
   your own ceiling, a job timeout, and Batch stops anything that passes it.
4. **Nothing to patch but one image.** No operating system of yours is on the
   internet between runs, because nothing of yours is running between runs.

What it asks in return: the tool and its database have to be built into a
container image, and there are two AWS services to configure instead of one.
That is about the same afternoon as building the machine image in section 10.

**The spending limits, restated for B:**

| Limit | Setting | What it stops |
| --- | --- | --- |
| Job timeout | 2 hours | one pathological sample |
| Most cores in use at once | 4, which is one job at a time | a burst of uploads running in parallel; the rest wait in the queue |
| Monthly budget with an action | $25; the action takes away the function's permission to submit jobs | a runaway month. There is no instance to stop, so the action removes the ability to start work |
| Trial budget, alert only | $200 | the trial itself overrunning |
| Upload size limit | section 7 | a job that is expensive before it starts |

The first two action-enabled budgets in an AWS account are free; ordinary
budgets with alerts are free. AWS still has no hard spending cap, so a budget
action acts shortly after the spend and not before it. With one job at a time,
the most the service could spend if it somehow ran without pause is about
$3.80 a day, which the $25 budget catches within a week.

**What changes elsewhere in this annex if B is adopted:** in section 4, the
instance becomes a job and its two self-stop mechanisms are no longer needed;
in section 5, the storage floor becomes the image; in section 10, items 4 and 5
become "a function that submits a Batch job" and "a container image". The page,
the pre-signed uploads, the one-day lifecycle rule, the retention notice and
the 200 dollar trial are exactly as written.

**What the trial should measure first**, because both remaining choices turn on
it: how long a real sample takes. That one number says whether four cores is
the right size and whether option C is on the table.

This is still a proposal. None of it is built, and none of it is built before
the approval at the top of this annex.

## 6. Retention: uploads and results are deleted daily

An **S3 lifecycle rule** expires everything under `jobs/` and `results/` after
**one day**. Not a cron job, not a script, not anyone remembering: the storage
layer does the deleting, and it keeps doing it if every other part of this is
forgotten.

This does three things at once:

- It keeps the storage cost at the "under $0.05" in the table above, whatever
  volume passes through.
- It bounds what is at stake if sequence data does leave the lab. A breach can
  only expose what arrived in the last day.
- It makes the service obviously unsuitable as a place to keep anything, which
  is the right message. Results are downloaded, not stored.

**It has to be stated plainly on the page**, above the upload control, not in a
privacy policy nobody opens:

> Files you upload and the results are deleted automatically after 24 hours.
> Download your results. Nothing is kept here.

A deliberate consequence: a job that fails overnight is gone by morning and has
to be resubmitted. That is the correct trade, and it needs to be said next to
the upload control too.

## 7. Upload limits

| Limit | Value | Why |
| --- | --- | --- |
| Per file | 200 MB | A pre-signed PUT handles this in one request. Larger needs multipart, which is more front-end code than this is worth |
| Per job | 2 files (`R1`, `R2`) | What a paired-end run takes |
| Accepted | `.fastq`, `.fastq.gz`, `.fq.gz` | Enforced by the pre-signed URL's content conditions, not by the browser |
| Concurrent jobs | 1 | One instance, one job at a time. The second waits |

200 MB of gzipped FASTQ is roughly 2 to 4 million reads, which is a small
sequencing run. **This is not where a full run goes.** A 20 GB dataset belongs
on a lab machine with the installed tool, and the page should say so rather
than let somebody start an upload that will not finish. That is not a
limitation to apologise for: it is the division of labour this annex argues
for in section 1.

## 8. What the wait actually looks like

An instance that is off by default is slower to respond, and the page has to be
honest about it:

| Stage | Time |
| --- | --- |
| Upload | seconds, for a file this size |
| Lambda starts the instance | 1 to 2 s |
| Stopped → running | 30 to 60 s |
| Boot and worker start | 30 to 60 s |
| **Before any work begins** | **about 1 to 2 minutes** |
| The run itself | 2 to 10 minutes, depending on read count |
| **Total, cold** | **about 3 to 12 minutes** |

If a second job arrives while the first is running, the instance is already up,
so it skips straight to the run — but it waits for the first job to finish,
because there is one instance. Two jobs submitted together means the second
finishes in roughly double the time.

The page should show a position in the queue and an honest estimate, and should
not pretend to be interactive. A progress bar that says "about 5 minutes" is
better than a spinner.

## 9. Lab computers reaching the service

This was raised separately and is the same thing. Two options, and the
recommendation is the first:

**Use the installed tool.** A lab computer has the tool, the database and the
CPU. Sending its data to a hosted service to get back what it could compute
locally in the same time is worse in every dimension: slower, costs money,
and moves the data off the machine for no gain. The hosted service is for
machines that do *not* have the tool.

**If a lab computer genuinely needs the hosted service** — because it cannot
install anything, which happens on managed university machines — then it uses
the same page as anyone else, over HTTPS through Cloudflare. There is no
special path, no VPN and no credential on the lab machine. Adding a private
route would mean managing identities for lab computers, which is a real
ongoing cost in attention, and this does not justify it.

What *would* justify a private route is the separate idea already noted for
later: gathering the lab's own sequences into S3 with older material in
Glacier. That is a storage problem, not a compute problem, and it needs
per-person credentials and an audit trail in a way that running a BLAST search
does not. It should be proposed on its own, not folded in here.

## 10. What would need to be built

Roughly, in order, if this is approved:

1. A page on actuallysmart.dev: upload control, the retention notice, the
   queue position, the results download.
2. A Cloudflare Worker that mints pre-signed S3 URLs, so no AWS credential
   ever reaches the browser.
3. The S3 bucket, with the one-day lifecycle rule and no public access.
4. A Lambda on S3 `ObjectCreated` that starts the instance if it is stopped.
5. An AMI with VirusMAPPER and a reference database, and a worker that polls,
   runs, uploads and stops itself.
6. The budget, the budget action and the CPU alarm from section 5.

Items 3 to 6 are an afternoon. Items 1 and 2 are the actual work, and they are
front-end work on a site that already exists.

## 11. Recommendation

Approve the shape, and only after the data question in section 2 is settled and
both teachers have approved (the precondition at the top).

**How each job runs:** section 5b compares the stop-and-start machine below
with two alternatives and recommends running each sample as a **Batch job on
Fargate** instead: about $1.30 a month at light use rather than $2.75, about
ten cents rather than $1.65 when nothing runs, and nothing that can be left
switched on. The list below is the original machine design, kept so the two can
be compared; everything in it except the first bullet applies to both.

If it is settled yes:

- `c7g.xlarge`, us-east-1, **stopped by default, started on demand**.
- No Elastic IP. No schedule. Cloudflare as the front door.
- One-day S3 lifecycle, stated on the page above the upload control.
- A $10 monthly budget with an action that stops the instance, and a two-hour
  hard runtime limit on the worker.
- Expect about **$3 a month**, with a **floor of about $1.65** when nothing
  runs.
- **Run it as a three-month trial behind the 200 dollar cap** (section 5a),
  with a $25 monthly budget action and a calendar reminder at the end, and set
  the real monthly budget from what the trial measures rather than from the
  estimates here. The likely answer is five or ten dollars a month.

And keep it visibly secondary to the installed tool, including on the page
itself: a line saying that this is a demonstration and that the full version is
a download, with a link.

---

### Sources

All figures retrieved 30 December 2026.

- EC2 on-demand: [t4g.medium](https://aws-pricing.com/t4g.medium.html),
  [c7g.xlarge](https://aws-pricing.com/c7g.xlarge.html)
- EBS `gp3` at $0.08/GB-month, from the AWS price list published 29 October
  2026: [EBS pricing](https://slashcloudbill.com/blog/ebs-pricing/)
- S3 Standard at $0.023/GB-month, Glacier Flexible at $0.0036, Glacier Deep
  Archive at $0.00099, checked 16 December 2026:
  [S3 pricing](https://www.nops.io/aws-s3-pricing/)
- Public IPv4 at $0.005/hour, effective 1 February 2024:
  [AWS News Blog](https://aws.amazon.com/blogs/aws/new-aws-public-ipv4-address-charge-public-ip-insights)
- Fargate, Linux/ARM, us-east-1: $0.0000089944 per vCPU-second and
  $0.0000009889 per GB-second; 20 GB of ephemeral storage included:
  [AWS Fargate pricing](https://aws.amazon.com/fargate/pricing/)
- AWS Batch, "There is no additional charge for AWS Batch":
  [AWS Batch pricing](https://aws.amazon.com/batch/pricing/)
- Lambda limits — 1,800 seconds maximum run time, 10,240 MB memory, 10,240 MB
  of `/tmp`, 10 GB container image:
  [Lambda quotas](https://docs.aws.amazon.com/lambda/latest/dg/gettingstarted-limits.html)
- Lambda price and free allowance — $0.0000166667 per GB-second on x86, with
  1,000,000 requests and 400,000 GB-seconds a month free:
  [AWS Lambda pricing](https://aws.amazon.com/lambda/pricing/)
- ECR private storage at $0.10 per GB-month, transfer within the region free:
  [Amazon ECR pricing](https://aws.amazon.com/ecr/pricing/)
- Budgets — alerts free, the first two action-enabled budgets free, $0.10 a day
  for each one after:
  [AWS Budgets pricing](https://aws.amazon.com/aws-cost-management/aws-budgets/pricing/)
