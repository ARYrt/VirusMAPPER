#!/usr/bin/env bash
# Spend, runs, and whether the beta is on. Changes nothing.
source "$(dirname "${BASH_SOURCE[0]}")/common.sh"
need aws
require_beta
account=$(account_id)
budget=$(output "$STACK" BudgetName)
scope=$(parameter "$STACK" BudgetScope)
month=$(date -u +%Y-%m)

echo "Beta stopped:         $(paused)"
queue=$(output "$STACK" JobQueue)
echo "Job queue:            $(aws batch describe-job-queues --job-queues "$queue" \
  --query 'jobQueues[0].[state,status]' --output text)"
for state in RUNNABLE STARTING RUNNING; do
  echo "Jobs $state: $(aws batch list-jobs --job-queue "$queue" --job-status "$state" \
    --query 'length(jobSummaryList)' --output text)"
done
used=$(aws dynamodb get-item --table-name "$(output "$STACK" Table)" \
  --key "{\"pk\": {\"S\": \"month#$month\"}}" --query Item.used.N --output text)
echo "Runs counted in $month: ${used/None/0} of $(parameter "$STACK" RunsPerMonth)"

echo
echo "Spend this month:     \$$(budget_spend) of \$$(parameter "$STACK" StopAtUsd)," \
  "counting the whole $scope"
echo "                      AWS refreshes this up to three times a day, so it runs hours behind."
echo "Budget action:        $(aws budgets describe-budget-action --account-id "$account" \
  --budget-name "$budget" --action-id "$(output "$STACK" BudgetActionId)" \
  --query Action.Status --output text)   (STANDBY means armed)"
echo "Deny policy attached: $(deny_attached)"

if [[ $scope == tag ]]; then
  # This one call is to Cost Explorer, which AWS bills at about a cent.
  state=$(aws ce list-cost-allocation-tags --tag-keys "$TAG_KEY" \
    --query 'CostAllocationTags[0].Status' --output text)
  echo "Cost tag '$TAG_KEY':   $state"
  [[ $state == Active ]] || echo "  WARNING: the budget sees nothing until this tag is Active." \
    "Billing console > Cost allocation tags."
fi
