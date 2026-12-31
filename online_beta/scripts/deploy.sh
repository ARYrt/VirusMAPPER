#!/usr/bin/env bash
# Create or update the beta. Safe to run again.
#   ./deploy.sh               everything
#   ./deploy.sh --skip-image  keep the job image that is already deployed
source "$(dirname "${BASH_SOURCE[0]}")/common.sh"
need aws python3 git

skip_image=no
case ${1:-} in
  "") ;;
  --skip-image) skip_image=yes ;;
  *) die "unknown option $1" ;;
esac
[[ $skip_image == yes ]] || need docker

[[ -f $CONFIG ]] || die "copy $HERE/beta.env.example to $CONFIG and fill it in first"
VCPU=4 MEMORY_MB=8192 MAX_MINUTES=60 RUNS_PER_MONTH=60 BUDGET_SCOPE=account
# shellcheck source=/dev/null
source "$CONFIG"
for name in PAGE_HOST ACCESS_TEAM_DOMAIN ACCESS_AUD INVITED_EMAILS ALERT_EMAIL CEILING_USD STOP_AT_USD; do
  [[ -n ${!name:-} ]] || die "$name is empty in $CONFIG"
done
[[ $PAGE_HOST != *example.org ]] || die "PAGE_HOST is still the example"
IFS=, read -ra people <<<"$INVITED_EMAILS"
(( ${#people[@]} <= MAX_PEOPLE )) || die "at most $MAX_PEOPLE people can be invited"

echo "== What a month can cost"
python3 "$HERE/cost.py" --vcpu "$VCPU" --memory-mb "$MEMORY_MB" --minutes "$MAX_MINUTES" \
  --runs "$RUNS_PER_MONTH" --stop-at "$STOP_AT_USD" --ceiling "$CEILING_USD"

echo
echo "This creates paid resources in AWS account $(account_id), us-east-1."
read -rp "Type yes to continue: " answer
[[ $answer == yes ]] || die "nothing was changed"

echo "== Registry"
aws cloudformation deploy --stack-name "$REGISTRY_STACK" \
  --template-file "$BETA/infra/registry.yaml" \
  --tags "$TAG_KEY=$TAG_VALUE" --no-fail-on-empty-changeset
repository=$(output "$REGISTRY_STACK" RepositoryUri)
code_bucket=$(output "$REGISTRY_STACK" CodeBucket)

if [[ $skip_image == yes ]]; then
  require_beta
  image=$(parameter "$STACK" ImageUri)
else
  echo "== Job image"
  image=$repository:$(git -C "$REPO" rev-parse --short HEAD)-$(date -u +%Y%m%d%H%M%S)
  # Without the attestation extras, so that one build is one stored image.
  BUILDX_NO_DEFAULT_ATTESTATIONS=1 docker build --platform linux/amd64 \
    -f "$BETA/job/Dockerfile" -t "$image" "$REPO"
  aws ecr get-login-password | docker login --username AWS --password-stdin "${repository%%/*}"
  docker push "$image"
fi

echo "== Function code"
build=$(mktemp -d)
trap 'rm -rf "$build"' EXIT
python3 "$HERE/package.py" "$build"
for part in api stop; do
  file=$(basename "$build/$part"-*.zip)
  aws s3 cp --only-show-errors "$build/$file" "s3://$code_bucket/$file"
done

echo "== Beta"
aws cloudformation deploy --stack-name "$STACK" \
  --template-file "$BETA/infra/beta.yaml" \
  --capabilities CAPABILITY_IAM --no-fail-on-empty-changeset \
  --tags "$TAG_KEY=$TAG_VALUE" \
  --parameter-overrides \
    "ImageUri=$image" \
    "CodeBucket=$code_bucket" \
    "ApiCodeKey=$(basename "$build"/api-*.zip)" \
    "StopCodeKey=$(basename "$build"/stop-*.zip)" \
    "PageOrigin=https://$PAGE_HOST" \
    "AccessTeamDomain=$ACCESS_TEAM_DOMAIN" \
    "AccessAud=$ACCESS_AUD" \
    "InvitedEmails=$INVITED_EMAILS" \
    "AlertEmail=$ALERT_EMAIL" \
    "Vcpu=$VCPU" "MemoryMb=$MEMORY_MB" \
    "MaxMinutes=$MAX_MINUTES" "TimeoutSeconds=$((MAX_MINUTES * 60))" \
    "RunsPerMonth=$RUNS_PER_MONTH" \
    "StopAtUsd=$STOP_AT_USD" "BudgetScope=$BUDGET_SCOPE"

echo
echo "Deployed. The Cloudflare Worker forwards to:"
echo "  $(output "$STACK" FunctionUrl)"
if [[ $(paused) == yes ]]; then
  echo "NOTE: the beta is stopped. ./start.sh turns it on."
fi
