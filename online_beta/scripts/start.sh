#!/usr/bin/env bash
# Turn the beta back on after ./stop.sh or after the budget stopped it.
# Refuses while the month's spend is at the limit: AWS would not stop it twice.
source "$(dirname "${BASH_SOURCE[0]}")/common.sh"
need aws python3
require_beta
account=$(account_id)
budget=$(output "$STACK" BudgetName)
action=$(output "$STACK" BudgetActionId)
spend=$(budget_spend)
limit=$(parameter "$STACK" StopAtUsd)
python3 -c 'import sys; sys.exit(float(sys.argv[1]) >= 0.99 * float(sys.argv[2]))' \
  "$spend" "$limit" \
  || die "\$$spend of \$$limit is spent this month. Start it again next month."

action_status() {
  aws budgets describe-budget-action --account-id "$account" --budget-name "$budget" \
    --action-id "$action" --query Action.Status --output text
}
execute() {
  aws budgets execute-budget-action --account-id "$account" --budget-name "$budget" \
    --action-id "$action" --execution-type "$1" >/dev/null
}
wait_for() {
  local try
  for try in $(seq 30); do
    [[ $(action_status) == "$1" ]] && return
    sleep "$(( try < 5 ? 2 : 5 ))"
  done
  die "the budget action is $(action_status), not $1. Nothing was switched on."
}

# Undo the budget's action, then arm it again, before anything can run.
if [[ $(action_status) == EXECUTION_SUCCESS ]]; then
  execute REVERSE_BUDGET_ACTION
  wait_for REVERSE_SUCCESS
fi
if [[ $(action_status) == REVERSE_SUCCESS ]]; then
  execute RESET_BUDGET_ACTION
fi
wait_for STANDBY
if [[ $(deny_attached) == yes ]]; then
  aws iam detach-role-policy --role-name "$(output "$STACK" ApiRole)" \
    --policy-arn "$(output "$STACK" DenyPolicy)"
fi

function=$(output "$STACK" ApiFunction)
aws batch update-job-queue --job-queue "$(output "$STACK" JobQueue)" --state ENABLED >/dev/null
aws lambda update-function-url-config --function-name "$function" --auth-type NONE >/dev/null
aws lambda delete-function-concurrency --function-name "$function"
[[ $(paused) == no ]] || die "the API is still switched off"
echo "Started. The budget action is armed."
