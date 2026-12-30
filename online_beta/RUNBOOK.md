# Runbook: the closed online beta

For the owner of the AWS and Cloudflare accounts. **Nothing is deployed until
you do step 4.** Every command runs in AWS CloudShell, a terminal inside the AWS
website, so nothing is installed on your computer and no AWS key is created.

| | |
| --- | --- |
| Who gets in | Three people at most, each by an e-mailed code |
| Upload | 200 MB per run, all files together |
| Expected cost | About $1 a month at a dozen runs, about $0.10 when idle |
| Most the runs can cost | $14.16 a month, before tax: 60 runs, each cut off at 60 minutes |
| AWS stops it at | $15 of recorded spending |

AWS has no true spending cap. Its billing data arrives hours late, so a budget
alone can overshoot. That is why there are two stops. The page counts runs and
refuses the 61st, which needs no billing data. The budget then switches the
service off at $15, which leaves room under $20 for a day's delay. The one cost
neither counts in advance is a flood of requests to the function's own address,
which only the budget would catch. Sources: [infra/PRICES.md](infra/PRICES.md).

## Deploy

Allow about an hour the first time.

### 1. Look at your AWS bill

Open **Billing and Cost Management > Bills**. The budget counts the whole
account, because that way it can only stop the beta too early, never too late.

- Your account normally costs a few dollars or less: keep `BUDGET_SCOPE=account`.
- It costs more: use a separate AWS account for the beta, or set
  `BUDGET_SCOPE=tag`. With `tag`, the budget reads zero until you activate the
  tag in step 7, so finish that step before inviting anyone.

### 2. Choose the address and set who may enter, in Cloudflare

Use a new name on a domain you have in Cloudflare, such as
`virusmapper-beta.example.org`. Do not create a DNS record for it.

1. Open **Zero Trust**. If you have not used it, choose a team name and the Free
   plan, which covers 50 people.
2. **Integrations > Identity providers > Add new identity provider > One-time PIN**.
3. **Access controls > Applications > Create new application > Self-hosted and
   private > Add public hostname**. Enter the address.
4. Add one policy. Action: **Allow**. Include: **Emails**, and type the three
   addresses. Do not use "Everyone" or "Emails ending in".
5. Choose One-time PIN as the login method and a session of 24 hours. Create.
6. Edit the application, **Additional settings**, and copy the **Application
   Audience (AUD) Tag**. Copy your team domain too: `yourteam.cloudflareaccess.com`.

### 3. Fill in the settings

Sign in to AWS, choose region **US East (N. Virginia)**, and open **CloudShell**
(the terminal icon at the top).

```bash
git clone --depth 1 -b online-beta https://github.com/ARYrt/VirusMAPPER.git
cd VirusMAPPER/online_beta/scripts
cp beta.env.example beta.env
nano beta.env
```

### 4. Deploy

This is the step that creates paid resources. It prints the worst month first
and waits for you to type `yes`.

```bash
./deploy.sh
```

It takes 10 to 15 minutes and ends by printing an address that starts with
`https://` and ends with `.on.aws`. Copy it.

If the image does not build for lack of space, run the same commands on a Linux
computer that has Docker and a signed-in AWS CLI. If Docker says the base image
hit a data limit, wait a few minutes and run `./deploy.sh` again.

### 5. Confirm the AWS e-mail address and the budget

```bash
./status.sh
```

It should show no runs, not paused, and the budget action on `STANDBY`.

### 6. Connect the address

1. In Cloudflare, **Workers & Pages**: create a Worker and replace its code with
   [cloudflare/worker.js](cloudflare/worker.js). Deploy it.
2. In the Worker's settings, add a text variable named `ORIGIN` with the address
   from step 4.
3. **Settings > Domains & Routes**: disable the `workers.dev` address, then add a
   **Custom Domain** with the address from step 2.

### 7. Check it before inviting anyone

- [ ] Open the page in a private window. Cloudflare asks for an e-mail.
- [ ] An address that is not on the list never receives a code.
- [ ] You get in, and the page shows your address. If it says to sign in again
      after a correct code, the Worker is not receiving Cloudflare's signature:
      check that the Access application covers this exact address.
- [ ] Opening the `.on.aws` address directly is refused.
- [ ] A run with `testdata/reads/demo_positive_R1.fastq.gz` and `_R2`, against the
      demo catalogue, reports PVY and PVX.
- [ ] `./stop.sh` makes the page say it is paused, and `./start.sh` brings it back.
      This proves the same switch the budget uses.
- [ ] Only with `BUDGET_SCOPE=tag`: activate the tag `project` in **Billing > Cost
      allocation tags** once AWS lists it, up to a day later. `./status.sh` says
      when it is active.

## Add or remove a person

Two lists, because each one refuses strangers without trusting the other.

```bash
./people.sh list
./people.sh remove friend1@example.org
./people.sh add friend3@example.org
```

Then make the same change in the Cloudflare policy from step 2. Removal takes
effect when `people.sh` finishes, even for somebody who is still signed in. Three
people is the maximum.

## See what it has spent

`./status.sh` shows the month's spending as AWS last recorded it, the runs used and
whether the beta is paused. The figure can be a day behind. AWS also e-mails you
at about $5, $10 and $15.

## Stop and start

`./stop.sh` cancels running jobs, deletes uploads and switches the page off. The
budget does the same by itself. `./start.sh` turns everything back on, and refuses
while the month's spending is at the limit. After a budget stop the page stays
off, next month too, until you run it.

## Update

```bash
cd ~/VirusMAPPER && git pull && cd online_beta/scripts && ./deploy.sh
```

`./deploy.sh --skip-image` is faster when only the page or a setting changed. Run
the full version every month or two, because rebuilding the image is what brings
in security fixes. CloudShell deletes its files after 120 days without use; if
that happens, clone again and refill `beta.env`.

## Remove everything

```bash
./teardown.sh
```

Type the phrase it asks for. It deletes the page, the files, the records, the
image and the budget, then lists anything left. Then delete the Worker and the
Access application in Cloudflare by hand. Check the AWS bill a few days later.

## What happens to people's files

- Uploads are deleted when the run ends, whatever the outcome. If the job is
  killed before it can do that, AWS deletes them 24 to 48 hours after upload.
- Results are deleted 24 to 48 hours after the run, or at once with **Delete now**.
- The list of runs, with the person's address, the run name and the file names,
  is marked for deletion after three days. AWS usually removes it within a few
  days of that.
- Logs hold no sequences, addresses or file names, and are kept for 7 days, or 30
  for the stop function.
- You own the AWS account, so you could open a file while it exists. Tell your
  guests that.
- The laboratory's material must not be uploaded by anyone, you included.

## Not proven until the first deployment

Everything was tested on one computer: the page, the API, the job image and a
stand-in for AWS storage. No part has run on a real AWS or Cloudflare account. The
items most likely to need attention are whether CloudShell has room to build the
image, whether a new AWS account may use 4 processors at once (if runs stay
"waiting" for more than ten minutes, ask AWS to raise the quota *Fargate On-Demand
vCPU resource count*), and Cloudflare's menu names, which change.
