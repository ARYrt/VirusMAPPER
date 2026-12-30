# Shared by the other scripts. Not run on its own.
# shellcheck shell=bash
set -euo pipefail

export AWS_REGION=us-east-1 AWS_DEFAULT_REGION=us-east-1 AWS_PAGER=""
REGISTRY_STACK=virusmapper-beta-registry
STACK=virusmapper-beta
TAG_KEY=project
TAG_VALUE=virusmapper-beta
MAX_PEOPLE=3

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BETA=$(dirname "$HERE")
REPO=$(dirname "$BETA")
CONFIG=$HERE/beta.env
export HERE BETA REPO CONFIG REGISTRY_STACK TAG_KEY TAG_VALUE MAX_PEOPLE

die() { echo "ERROR: $*" >&2; exit 1; }

need() {
  local tool
  for tool in "$@"; do
    command -v "$tool" >/dev/null || die "$tool is not installed. Run this in AWS CloudShell."
  done
}

account_id() { aws sts get-caller-identity --query Account --output text; }

# output STACK KEY
output() {
  local value
  value=$(aws cloudformation describe-stacks --stack-name "$1" \
    --query "Stacks[0].Outputs[?OutputKey=='$2'].OutputValue | [0]" --output text)
  [[ -n $value && $value != None ]] || die "stack $1 has no output $2"
  echo "$value"
}

# parameter STACK KEY
parameter() {
  aws cloudformation describe-stacks --stack-name "$1" \
    --query "Stacks[0].Parameters[?ParameterKey=='$2'].ParameterValue | [0]" --output text
}

stack_exists() { aws cloudformation describe-stacks --stack-name "$1" >/dev/null 2>&1; }

require_beta() { stack_exists "$STACK" || die "the beta is not deployed in this account"; }

# "yes" when the API is switched off by either method the stop function uses.
paused() {
  local function limit auth
  function=$(output "$STACK" ApiFunction)
  limit=$(aws lambda get-function-concurrency --function-name "$function" \
    --query ReservedConcurrentExecutions --output text)
  auth=$(aws lambda get-function-url-config --function-name "$function" \
    --query AuthType --output text)
  if [[ $limit == 0 || $auth != NONE ]]; then echo yes; else echo no; fi
}

deny_attached() {
  local found
  found=$(aws iam list-attached-role-policies --role-name "$(output "$STACK" ApiRole)" \
    --query "AttachedPolicies[?PolicyArn=='$(output "$STACK" DenyPolicy)'] | length(@)" \
    --output text)
  if [[ $found == 0 ]]; then echo no; else echo yes; fi
}

# The month's spend as AWS Budgets last saw it. Free to ask.
budget_spend() {
  local spend
  spend=$(aws budgets describe-budget --account-id "$(account_id)" \
    --budget-name "$(output "$STACK" BudgetName)" \
    --query 'Budget.CalculatedSpend.ActualSpend.Amount' --output text)
  if [[ $spend == None ]]; then echo 0; else echo "$spend"; fi
}

invoke_stop() {
  local answer=$1 failed
  failed=$(aws lambda invoke --function-name "$(output "$STACK" StopFunction)" \
    --cli-read-timeout 150 --query FunctionError --output text "$answer")
  [[ $failed == None ]]
}
