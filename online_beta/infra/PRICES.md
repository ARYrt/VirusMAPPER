# Prices and limits, and where each was read

Read on 30 December 2026, for us-east-1, in US dollars before tax. "Price list"
means the machine-readable list AWS publishes at
`https://pricing.us-east-1.amazonaws.com/offers/v1.0/aws/<service>/current/us-east-1/index.json`,
which is the source its pricing pages are built from. `scripts/cost.py` holds
the three figures that decide the arithmetic.

## What the beta costs

One job is 4 vCPU and 8 GB: 4 × 0.04048 + 8 × 0.004445 + 0.005 for its public
address = **$0.2025 an hour**, billed by the second, five minutes a run added for
the image download and shutdown.

| Month | Arithmetic | Cost |
| --- | --- | --- |
| Nothing runs | two stored images | about **$0.10** |
| Light use: 12 runs of about 15 minutes | 4 h × 0.2025 + 0.10 | about **$0.90** |
| Light use, every run hitting the 60-minute limit | 13 h × 0.2025 + 0.10 | about **$2.75** |
| Worst case: all 60 runs hit the limit | 65 h × 0.2025 + 1.00 allowance | **$14.16** |
| Budget stop at $15 that arrives a day late | 15 + 24 h × 0.2025 | **$19.86** |

The 15 minutes is an assumption. The $1.00 allowance covers images, storage,
logs and requests, rounded up. Tax is not included: if AWS adds Colombian VAT at
19 percent, the worst case is $16.85. The budget counts tax.

Not in the arithmetic: a flood of requests to the function's public address. It
is refused at the first check and costs $0.20 a million plus a little compute;
the budget is what would catch it.

## Prices

| Item | Price | Source |
| --- | --- | --- |
| Fargate, Linux x86 | $0.04048 per vCPU-hour, $0.004445 per GB-hour | Price list `AmazonECS`; agrees with [Fargate pricing](https://aws.amazon.com/fargate/pricing/) |
| Fargate, Linux ARM | $0.03238 per vCPU-hour, $0.00356 per GB-hour, 20 percent less | the same |
| Fargate billing | per second from the start of the image download until the task ends, one minute minimum, 20 GB of disk included | [Fargate pricing](https://aws.amazon.com/fargate/pricing/) |
| Public IPv4 address | $0.005 an hour, in use or idle | Price list `AmazonVPC` |
| ECR storage | $0.10 per GB-month | Price list `AmazonECR` |
| S3 Standard | $0.023 per GB-month; $0.005 per 1,000 writes; $0.004 per 10,000 reads | Price list `AmazonS3` |
| Lambda | $0.20 per million requests; $0.0000133334 per GB-second on ARM | Price list `AWSLambda` |
| DynamoDB on demand | $0.625 per million writes, $0.125 per million reads, first 25 GB stored free | Price list `AmazonDynamoDB` |
| CloudWatch Logs | $0.50 per GB taken in, $0.03 per GB-month kept | Price list `AmazonCloudWatch` |
| Data out to the internet | first 100 GB a month free across the account, then $0.09 per GB | Price list `AWSDataTransfer` |
| SNS | first million requests and 1,000 e-mails a month free; none to Lambda | Price list `AmazonSNS` |
| Budgets | two action-enabled budgets free, then $0.10 a day each; ordinary budgets free | Price list `AWSBudgets`; [Budgets pricing](https://aws.amazon.com/aws-cost-management/aws-budgets/pricing/) |

x86 costs a quarter more than ARM here, about 4 cents an hour. It is used so that
the image can be built in CloudShell and on any ordinary PC without emulation.

## Limits and behaviour the design depends on

| Fact | Source |
| --- | --- |
| Budget data is refreshed up to three times a day, typically 8 to 12 hours apart, and the usage itself reaches billing late. Spending can pass the threshold before AWS acts | [Managing costs with Budgets](https://docs.aws.amazon.com/cost-management/latest/userguide/budgets-managing-costs.html) |
| At the start of a new period, a budget action that attached an IAM policy detaches it and is armed again | AWS blogs: [Budgets Actions launch](https://aws.amazon.com/blogs/aws-cloud-financial-management/get-started-with-aws-budgets-actions/), [cost overruns, part 2](https://aws.amazon.com/blogs/mt/manage-cost-overruns-part-2/). The user guide does not say |
| An action that was reversed is not evaluated again in that period unless it is reset, which is why `start.sh` resets it | [Reviewing a budget action](https://docs.aws.amazon.com/cost-management/latest/userguide/budgets-action-review.html) |
| S3 counts a one-day expiry from the object's creation and rounds up to the next midnight UTC: 24 to 48 hours | [Lifecycle rules](https://docs.aws.amazon.com/AmazonS3/latest/userguide/intro-lifecycle-rules.html) |
| Batch counts the time limit from the container's start, sends SIGTERM, then SIGKILL 30 seconds later. Best effort, "may take a few seconds longer". A job that hit the limit is not retried | [Job timeouts](https://docs.aws.amazon.com/batch/latest/userguide/job_timeouts.html) |
| Fargate allows 6 vCPU at once by default, and a new account may start lower. One job needs 4 | [Fargate quotas](https://docs.aws.amazon.com/general/latest/gr/ecs-service.html) |
| New accounts start with reduced Lambda concurrency; AWS gives no figure | [Lambda quotas](https://docs.aws.amazon.com/lambda/latest/dg/gettingstarted-limits.html) |
| Setting a function's reserved concurrency to 0 stops it. AWS also says 100 must stay unreserved, and does not say what an account below 100 is allowed. If it refuses, the stop function closes the address instead | [Reserved concurrency](https://docs.aws.amazon.com/lambda/latest/dg/configuration-concurrency.html) |
| A public function URL made since October 2025 needs two permissions, `InvokeFunctionUrl` and `InvokeFunction` | [Function URL access](https://docs.aws.amazon.com/lambda/latest/dg/urls-auth.html) |
| A new tag can take up to 24 hours to be offered for activation and up to 24 more to count | [Activating tags](https://docs.aws.amazon.com/awsaccountbilling/latest/aboutv2/activating-tags.html) |
| CloudShell has Docker, git, Python, jq and zip; 1 vCPU, 2 GB of memory; 1 GB kept in the home folder, deleted after 120 days unused; a session ends after 20 to 30 idle minutes | [Specifications](https://docs.aws.amazon.com/cloudshell/latest/userguide/vm-specs.html), [limits](https://docs.aws.amazon.com/cloudshell/latest/userguide/limits.html) |

## Not confirmed

- CloudShell's processor type and the disk Docker may use. AWS says only that
  Docker "has limited space". Its CLI instructions there use the x86_64 build.
- Nothing here has met a real AWS account. The templates pass `cfn-lint`, and the
  scripts were run against a stand-in for the AWS command line.
