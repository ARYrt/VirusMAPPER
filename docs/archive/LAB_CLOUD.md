# Set aside — computing for heavy jobs, owned by the laboratory

> **Set aside on 30 December 2026. This is not part of the proposal, and nothing
> below is asked of anyone.** The author took it out of what is put to the
> group's two supervisors: the tool is installed and run on the laboratory's
> own computers and needs none of this. **Nothing in it was ever built.** It is
> kept as a record of an idea, with ADR-024 in
> [`docs/project/DECISIONS.md`](../project/DECISIONS.md). Read the text below as it stood when it
> was an annex for Pablo Gutiérrez and Mauricio Marín.
>
> It had itself replaced an earlier annex, also withdrawn, which proposed
> running the laboratory's samples from a page on the thesis author's own
> website and own cloud account.

## 1. The rule this starts from

**The laboratory's sequence data does not leave the laboratory's computers.**

That is a fixed rule of this project. It is not a question put to anyone and
it is not a setting. VirusMAPPER is a program that is installed and run where
the data already is. It has no account and no upload, and it uses no network
during a run. That is the product, and it is complete without anything below.

Three things follow, and they are not open either:

- **No hosted version for the laboratory outside the institution.** Not on a
  personal website, not on a personal cloud account, not as a public page.
- **Nobody's personal money and nobody's personal account** carries the
  laboratory's computing.
- **If the laboratory ever wants more computing than a bench computer has, the
  only place worth proposing is one the laboratory itself owns:** machines the
  university controls, or a cloud account that is the university's, opened
  through its official channels and run under its own rules for data.

Whether a university account counts as "the laboratory's computers" is not
ours to decide. It is the first thing asked in section 8.

## 2. Is it needed at all?

Possibly not, and the honest order of options starts with the ones that cost
nothing.

**What has been measured is small.** The only timings for this tool are on the
bundled test files, a few thousand simulated reads, which finish in seconds. A
real sequencing library is millions of reads. How long one takes on a
laboratory computer **has not been measured**, and that single number decides
this whole annex. If a real sample finishes in minutes, or overnight, on the
computer already on the bench, nothing here is worth building.

| | What it is | Where the data is | Cost | What it needs from the university |
| --- | --- | --- | --- | --- |
| **A** | The laboratory's computers as they are | on the bench | nothing | nothing |
| **B** | One shared workstation or small server in the laboratory | in the room | one purchase | a budget line |
| **C** | The university's own research computing, if it has one | in the university | unknown to us | unknown to us |
| **D** | A cloud account the university controls, paying per job | in the university's account | cents per job | an account, and its data rules |

**This annex describes D because it is what was asked for.** It should be
chosen only if A, B and C have been considered and fall short. For most
laboratories, B is the answer to "the bench computer is too slow": it is
bought once, nothing leaves the room, and there is nothing to administer.

## 3. What we do not know, and is the university's to say

None of this could be established from outside, and none of it has been
assumed below.

- Whether the university has an agreement with any cloud provider, has
  institutional accounts or research credits, or runs computing of its own
  that a research group can use.
- What the university's rules say about where research data may be processed
  and stored, and whether the funders of the work the samples come from add
  conditions of their own.
- Which office would open such an account, and who would be its owner on
  paper.
- Who would pay, from which budget, and who would look after it once the
  person who set it up has moved on.

A design that answered these for the university would be the mistake the
withdrawn annex made in a different form. They are listed as questions in
section 8.

## 4. The shape, if D is chosen

Seven requirements. Each follows from the rule in section 1, and any design
that meets them would do; the provider is the university's choice.

1. **It runs in an account the university owns.** No personal account, card or
   domain anywhere in it.
2. **There is no public page.** Nothing can be reached by someone the
   laboratory has not named.
3. **The laboratory decides who may submit**, by name, and each person signs in
   as themselves with the identity the university already gives them.
4. **It pays per job and nothing runs between jobs.** No machine that can be
   left on.
5. **Nothing is kept.** A job deletes the reads it was given when it ends.
   Results are removed within two days (section 6).
6. **There is a spending limit that stops new work**, set by whoever pays.
7. **It is the same program.** A job runs the released tool against a catalogue
   the laboratory built, and writes the same files, with the same
   `run_manifest.json`, as a run on the bench. A result from it can be audited
   exactly like a local one.

### A worked example

The example uses Amazon Web Services, for one reason: its prices are public and
were checked on 30 December 2026, so the arithmetic can be shown. It is not a
recommendation of a provider. The other large providers offer the same shape, a
job that exists only while it runs.

- The released tool and a catalogue are packed into one container image, kept
  in the account's private image store.
- A person the laboratory has named signs in and submits a sample. The reads go
  into a private, encrypted storage bucket that has no public access.
- AWS Batch runs that image once, on Fargate, with four cores and 8 GB of
  memory and a time limit of two hours. Batch itself costs nothing. The seconds
  of processor and memory are what is paid for.
- The job writes its results to the bucket, deletes the reads it was given, and
  exits. Billing stops when the program stops. There is no server to patch and
  none to forget.

This is the "job on Fargate" design that the withdrawn annex compared with a
stop-and-start server and with a function alone, and recommended. The reasons
carry over unchanged: nothing can be left running, the cost of an idle month
is the storage of one image, a job may take five minutes or fifty, and there
is one image to keep current.

## 5. What it would cost

Public list prices, Linux on ARM, region us-east-1: $0.0000089944 per processor
core per second and $0.0000009889 per GB of memory per second. They are
indicative only. A university agreement may carry its own prices, and prices
differ by region and were not checked for any other.

| Size of job | Per hour |
| --- | --- |
| 4 cores, 8 GB | about **$0.16** |
| 16 cores, 32 GB | about **$0.63** |

| | Each month |
| --- | --- |
| Nothing runs | about **$0.10**: one stored image at $0.10 per GB-month, and near-empty storage |
| 30 jobs of 15 minutes at 4 cores | about **$1.30**: $1.19 of processor and memory, the rest the image, the storage and the public address a job holds while it runs |
| 100 hours at 4 cores | about **$16** |
| 100 hours at 16 cores | about **$63** |

**The fifteen minutes is an assumption, not a measurement.** "Heavy" was the
word used for these jobs, so the lower rows may be the realistic ones. The
first thing to do in any trial is to time one real sample (section 2), on the
bench, before any account exists.

**The limit.** A monthly budget with an action attached: when it is reached,
the permission to submit new jobs is taken away, so the limit stops work and
does not merely send an e-mail. The figure belongs to whoever pays. **$25 a
month** is a sensible first figure: far above light use, so that it is reached
only when something has gone wrong, and small enough that a mistake costs
little. Each job also has its own two-hour limit and the account a ceiling on
cores in use at once, so one bad sample or a burst of submissions cannot spend
the month.

## 6. Retention: nothing is kept longer than two days

Two mechanisms, one behind the other.

**Each job deletes the reads it was given when it ends**, whether it succeeded
or failed. The reads are the sensitive part, and they are then gone in the time
a run takes.

**A storage lifecycle rule of one day removes everything else**: results, and
anything a job that died left behind. It is the storage layer's own rule, not a
script and not anyone remembering, so it keeps working if every other part is
forgotten.

**"One day" is not 24 hours.** The storage service acts on such a rule once a
day, at midnight UTC, which is seven in the evening in Colombia, and removes an
object at the first midnight *after* it has turned a day old. A result written
at 10:00 UTC is a day old at 10:00 UTC the next day and is removed at the
midnight after that: 38 hours. The window is between 24 and 48 hours, and the provider adds
that the removal itself can follow that moment with some delay. So what is
promised is **within two days**, and whoever submits is told this where they
submit:

> Your reads are deleted when your run ends. Results are deleted within two
> days. Download them. Nothing is kept here.

A consequence, on purpose: a job that fails has to be submitted again with its
files, because they went when it ended.

## 7. What would have to be built, and what this is not

Nothing below exists.

1. A container image of the released tool with a catalogue the laboratory
   built.
2. The job definition and its queue, with the time limit and the ceiling on
   cores.
3. The private bucket, with the lifecycle rule, and a role for the job that can
   read what it was given, write its results, and delete its own input.
4. A way to submit: a short command that uploads and submits as the person
   signed in. There is no `virusmapper submit` today.
5. The budget and its action.
6. One page naming who owns the account, who pays, who administers it, and who
   may submit.

The work is small, days and not weeks. It cannot begin until an account exists
and someone at the university can grant access to it.

**What this is not:**

- **Not a replacement for the installed tool.** The installed, offline tool is
  the product. A bench tool has to work on a computer with no internet, and
  nothing here may become the thing that is maintained while that one is
  neglected.
- **Not a change to how detection works.** The same deterministic program, the
  same catalogue, the same report with the same constraints.
- **Not an archive.** Keeping the laboratory's own sequences for years is a
  different problem, with different needs: storage, access for each person, a
  record of who read what. It is not proposed here. The rule in section 1 would
  apply to it in the same way.

## 8. What is asked of you

1. **Does a university-controlled account count as inside the laboratory**, for
   the purposes of the rule in section 1? If not, this annex closes here, and
   options A and B remain.
2. **Is there a need?** Are there runs that a bench computer cannot finish in a
   reasonable time? Timing one real sample would answer it.
3. **What does the university offer?** Computing of its own, an agreement with
   a provider, institutional accounts, and through which office.
4. **What do the university's rules, and the funders', say** about where this
   data may be processed?
5. **If the answers lead to D:** who owns the account, who pays, who
   administers it, and who may submit.

If the answer to the second question is no, nothing is lost. The installed tool
already does everything the laboratory needs, and this annex closes unbuilt.

---

### Sources

Prices and limits retrieved 30 December 2026.

- Fargate, Linux on ARM, us-east-1: $0.0000089944 per vCPU-second and
  $0.0000009889 per GB-second:
  [AWS Fargate pricing](https://aws.amazon.com/fargate/pricing/)
- AWS Batch, "There is no additional charge for AWS Batch":
  [AWS Batch pricing](https://aws.amazon.com/batch/pricing/)
- Private image storage at $0.10 per GB-month:
  [Amazon ECR pricing](https://aws.amazon.com/ecr/pricing/)
- A public address at $0.005 an hour while a job holds one:
  [AWS News Blog](https://aws.amazon.com/blogs/aws/new-aws-public-ipv4-address-charge-public-ip-insights)
- Budgets: alerts free, the first two budgets with an action free:
  [AWS Budgets pricing](https://aws.amazon.com/aws-cost-management/aws-budgets/pricing/)
- When a one-day lifecycle rule acts, "Amazon S3 rounds the transition or
  expiration date of an object to midnight UTC the next day", and that there
  "might be some delay" before the removal itself:
  [Troubleshooting Amazon S3 Lifecycle issues](https://docs.aws.amazon.com/AmazonS3/latest/userguide/troubleshoot-lifecycle.html)
