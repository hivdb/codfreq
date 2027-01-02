# Deployment

A [CDK](https://docs.aws.amazon.com/cdk/v2/guide/) stack with both parts of CodFreq:

- the controller: API Gateway and a Lambda function (`lambda-controller/main.py`, Python 3.13);
- the runner: the Fargate task definition of the Docker image.

The settings are in `environments/prod.toml`. Another environment would be another file
there, with its own `name_prefix`. The stack only refers to the
bucket, the ECS cluster, the network and the image repository. It never creates,
changes or deletes them, except for the profiles in the bucket.

## Profiles

A deployment makes `profiles/` in the bucket equal to the folder `profiles/` of this
repository: files that are not in the folder are deleted. This happens before the
controller and the runner change, and only if the folder has changed since the last
deployment. Deleting the stack keeps the files.

An environment that shares the bucket of production must not upload them
(`upload_profiles`).

## Deploying

1. Merge the changes to `main`. This starts the workflow
   [Deploy](https://github.com/hivdb/codfreq/actions/workflows/deploy.yml), except for
   changes of only documentation or tests. To start it by hand, select *Run workflow*
   and keep the branch `main`.
2. Wait until the tests of `main` pass. The workflow does not check this.
3. The run waits for a reviewer of the environment `prod`. Open it, select
   *Review deployments*, `prod`, and *Approve and deploy*. To leave the website as it is,
   do nothing: the next run replaces the one that waits, and contains its changes.
4. It takes about five minutes: it builds the image for arm64, tests it, pushes it with
   the commit as its tag, and deploys the stack. The address of the API is in the summary.
5. Submit a FASTQ file on the website to see that it works.

Tasks that run during the deployment finish with the image they started with.

If a step fails, the website keeps the version it had: CloudFormation takes back what it
changed. To go back to an older version, revert the changes on `main` and deploy again.

Production is deployed only in this way, so `make cdk-deploy ENV=prod` works only in the
workflow.

The image `latest` on Docker Hub is not part of this. The workflow
[Release image](https://github.com/hivdb/codfreq/actions/workflows/release-image.yml) pushes
it, for users of `bin-wrapper/align-all-docker`.

To see the changes before a deployment, with `uv`, Node.js and AWS credentials:

```bash
make cdk-diff ENV=prod ARGS="-c image_tag=<commit>"
```

Every setting can be replaced like `image_tag`, for example `-c runner_cpu=8192`.

## Before the first deployment

Once, with the credentials of an administrator:

1. `npx aws-cdk@2 bootstrap aws://<account>/us-west-2`
2. In the settings of the repository on GitHub, create the environment `prod`. Allow
   only the branch `main` in it, and add a required reviewer.
3. `make cdk-deploy ENV=github` creates the role `CodFreqDeploy-prod`. If the account already trusts GitHub (see
   `aws iam list-open-id-connect-providers`), add `ARGS="-c provider=existing"`.

The rules of step 2 are important. A job in this environment can deploy any
stack with the rights of `cdk bootstrap`, by default those of an administrator. Without
the rule for branches, everyone who can push a branch to this repository has them.

## The address of the API

The website uses `codfreq-api.hivdb.org` (`domain` in `environments/prod.toml`), which was
made by hand before this stack. The first deployment with this setting points it to the API
of the stack. From then on, each deployment changes what the website uses at once.

The controller and the runner from before this stack still exist, with other names. To go
back to them, point the domain to the old API, either in the console (API Gateway, Custom
domain names, API mappings) or with:

```bash
aws apigateway update-base-path-mapping --region us-west-2 \
  --domain-name codfreq-api.hivdb.org --base-path '(none)' \
  --patch-operations op=replace,path=/restapiId,value=<ID> op=replace,path=/stage,value=<stage>
```

A later deployment does not undo this. Use the same command with the ID in `ApiUrl` and the
stage `prod`.

Each controller knows only the tasks that it started itself while they run. Finished tasks
open with both, they are in the same bucket. The old runner reads the same profiles.

After some weeks, remove the old function, API and task definition by hand.
