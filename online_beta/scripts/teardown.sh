#!/usr/bin/env bash
# Delete the beta and everything in it. Cannot be undone. Safe to run again.
source "$(dirname "${BASH_SOURCE[0]}")/common.sh"
need aws python3
echo "This deletes the beta from AWS account $(account_id): the page's API, uploads,"
echo "results, run records, the job image and the budget."
read -rp "Type 'delete $STACK' to continue: " answer
[[ $answer == "delete $STACK" ]] || die "nothing was changed"

# Only for the two buckets these stacks made; neither keeps old versions.
empty() { aws s3 rm --recursive --only-show-errors "s3://$1"; }

# The bucket's name, or nothing if this stack no longer holds one.
bucket_in() {
  aws cloudformation describe-stack-resources --stack-name "$1" \
    --query "StackResources[?LogicalResourceId=='$2' && ResourceStatus!='DELETE_COMPLETE']
             .PhysicalResourceId | [0]" --output text | sed 's/^None$//'
}

if stack_exists "$STACK"; then
  log=$(mktemp)
  trap 'rm -f "$log"' EXIT
  # Ends running jobs, which hold network interfaces in the subnet.
  if (invoke_stop "$log") 2>/dev/null; then
    queue=$(output "$STACK" JobQueue)
    for _ in $(seq 24); do
      left=$(aws batch list-jobs --job-queue "$queue" --job-status RUNNING \
        --query 'length(jobSummaryList)' --output text)
      [[ $left == 0 ]] && break
      echo "waiting for a job to end"; sleep 10
    done
  else
    echo "NOTE: the stop function did not finish; carrying on with the deletion"
  fi
  # A policy the budget attached would block its own deletion.
  if [[ $(deny_attached 2>/dev/null || true) == yes ]]; then
    aws iam detach-role-policy --role-name "$(output "$STACK" ApiRole)" \
      --policy-arn "$(output "$STACK" DenyPolicy)"
  fi
  bucket=$(bucket_in "$STACK" DataBucket)
  [[ -z $bucket ]] || empty "$bucket"
  aws cloudformation delete-stack --stack-name "$STACK"
  echo "deleting $STACK, a few minutes"
  aws cloudformation wait stack-delete-complete --stack-name "$STACK"
fi

if stack_exists "$REGISTRY_STACK"; then
  bucket=$(bucket_in "$REGISTRY_STACK" CodeBucket)
  [[ -z $bucket ]] || empty "$bucket"
  aws cloudformation delete-stack --stack-name "$REGISTRY_STACK"
  echo "deleting $REGISTRY_STACK"
  aws cloudformation wait stack-delete-complete --stack-name "$REGISTRY_STACK"
fi

echo
echo "Both stacks are gone. Anything AWS still lists with the beta's tag (recently"
echo "deleted resources can stay on this list for a while):"
aws resourcegroupstaggingapi get-resources \
  --tag-filters "Key=$TAG_KEY,Values=$TAG_VALUE" \
  --query 'ResourceTagMappingList[].ResourceARN' --output text
echo "Log groups left:"
for prefix in "/aws/lambda/$STACK" "/$STACK/"; do
  aws logs describe-log-groups --log-group-name-prefix "$prefix" \
    --query 'logGroups[].logGroupName' --output text
done
echo
echo "Still to remove by hand in Cloudflare: the Worker, its address and the Access application."
