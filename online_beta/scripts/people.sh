#!/usr/bin/env bash
# Who the API accepts. Cloudflare Access keeps its own list: change both.
#   ./people.sh list
#   ./people.sh add someone@example.org
#   ./people.sh remove someone@example.org     takes effect at once
source "$(dirname "${BASH_SOURCE[0]}")/common.sh"
need aws jq
usage="usage: ./people.sh list | add EMAIL | remove EMAIL"
action=${1:-}
email=$(tr '[:upper:]' '[:lower:]' <<<"${2:-}")
case $action in
  list) [[ $# == 1 ]] || die "$usage" ;;
  add|remove)
    [[ $# == 2 ]] || die "$usage"
    [[ $email =~ ^[^@,[:space:]]+@[^@,[:space:]]+\.[^@,[:space:]]+$ ]] \
      || die "that is not an e-mail address" ;;
  *) die "$usage" ;;
esac

require_beta
IFS=, read -ra people <<<"$(parameter "$STACK" InvitedEmails | tr '[:upper:]' '[:lower:]')"
if [[ $action == list ]]; then
  printf '%s\n' "${people[@]}"
  exit
fi

kept=()
present=no
for person in "${people[@]}"; do
  if [[ $person == "$email" ]]; then present=yes; else kept+=("$person"); fi
done
if [[ $action == add ]]; then
  [[ $present == no ]] || { echo "$email is already invited"; exit; }
  (( ${#people[@]} < MAX_PEOPLE )) || die "$MAX_PEOPLE people are already invited; remove one first"
  kept+=("$email")
else
  [[ $present == yes ]] || { echo "$email is not on the list"; exit; }
  (( ${#kept[@]} > 0 )) || die "that would leave nobody. ./stop.sh closes the beta to everyone"
fi
list=$(IFS=,; echo "${kept[*]}")

# Every other setting stays as it is deployed.
parameters=$(aws cloudformation describe-stacks --stack-name "$STACK" \
  --query 'Stacks[0].Parameters[].ParameterKey' --output json |
  jq -c --arg list "$list" \
    'map(if . == "InvitedEmails" then {ParameterKey: ., ParameterValue: $list}
         else {ParameterKey: ., UsePreviousValue: true} end)')
aws cloudformation update-stack --stack-name "$STACK" --use-previous-template \
  --capabilities CAPABILITY_IAM --parameters "$parameters" >/dev/null
aws cloudformation wait stack-update-complete --stack-name "$STACK"
if [[ -f $CONFIG ]]; then
  sed -i "s|^INVITED_EMAILS=.*|INVITED_EMAILS=$list|" "$CONFIG"
fi
echo "Invited now:"
printf '  %s\n' "${kept[@]}"
echo "Make the same change in Cloudflare Zero Trust > Access > the beta's policy."
