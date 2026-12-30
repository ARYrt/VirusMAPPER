"""Stop the beta. Called by the monthly budget, or by scripts/stop.sh.

Each step is tried whatever happened to the one before it, because a stop that
gives up halfway is the failure this exists to prevent. If any step failed the
function raises at the end, so that the caller sees it and SNS tries again.
Every step is safe to repeat.
"""

import json
import os

import boto3

ACTIVE = ("SUBMITTED", "PENDING", "RUNNABLE", "STARTING", "RUNNING")
REASON = "The beta was stopped"


def switch_api_off(aws, env):
    function = env["API_FUNCTION"]
    try:
        aws("lambda").put_function_concurrency(
            FunctionName=function, ReservedConcurrentExecutions=0)
        return "the API accepts no requests"
    except Exception as error:
        # A new account can have a very small concurrency limit, and AWS keeps
        # part of the limit back. Closing the public address does the same job.
        aws("lambda").update_function_url_config(FunctionName=function, AuthType="AWS_IAM")
        return "the API address is closed (concurrency was refused: %s)" % error


def disable_queue(aws, env):
    aws("batch").update_job_queue(jobQueue=env["JOB_QUEUE"], state="DISABLED")
    return "the queue starts nothing"


def cancel_jobs(aws, env):
    batch = aws("batch")
    stopped = 0
    for status in ACTIVE:
        pages = batch.get_paginator("list_jobs").paginate(
            jobQueue=env["JOB_QUEUE"], jobStatus=status)
        for job in [job for page in pages for job in page["jobSummaryList"]]:
            batch.terminate_job(jobId=job["jobId"], reason=REASON)
            stopped += 1
    return "%d job(s) cancelled" % stopped


def delete_uploads(aws, env):
    s3 = aws("s3")
    deleted = 0
    for page in s3.get_paginator("list_objects_v2").paginate(
            Bucket=env["BUCKET"], Prefix="uploads/"):
        keys = [{"Key": item["Key"]} for item in page.get("Contents", [])]
        if keys:
            answer = s3.delete_objects(
                Bucket=env["BUCKET"], Delete={"Objects": keys, "Quiet": True})
            if answer.get("Errors"):
                raise RuntimeError("%d upload(s) not deleted" % len(answer["Errors"]))
            deleted += len(keys)
    return "%d upload(s) deleted" % deleted


STEPS = (switch_api_off, disable_queue, cancel_jobs, delete_uploads)


def handler(event, context, aws=boto3.client, env=os.environ):
    done, failed = {}, {}
    for step in STEPS:
        try:
            done[step.__name__] = step(aws, env)
        except Exception as error:
            failed[step.__name__] = "%s: %s" % (type(error).__name__, error)
    print(json.dumps({"done": done, "failed": failed}))
    if failed:
        raise RuntimeError("the stop is incomplete: " + json.dumps(failed))
    return done
