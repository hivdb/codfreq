# Deployment

A [CDK](https://docs.aws.amazon.com/cdk/v2/guide/) stack with both parts of CodFreq:

- the controller: API Gateway and a Lambda function (`lambda-controller/main.py`, Python 3.13);
- the runner: the Fargate task definition of the Docker image.

The settings are in `environments/prod.toml`. Another environment would be another file
there, with its own `name_prefix`. The stack only refers to the
bucket, the ECS cluster, the network and the image repository. It never creates,
changes or deletes them, except for the profiles in the bucket.

## Profiles

A deployment makes `profiles/` in the bucket equal to the folder
`profiles/` of this repository, like `make deploy-profiles`: files that are not in
the folder are deleted. This happens before the controller and the runner change,
and only if the folder has changed since the last deployment. Deleting the stack
keeps the files.

An environment that shares the bucket of production must not upload them
(`upload_profiles`).

## Deploying

Run the workflow [Deploy](https://github.com/hivdb/codfreq/actions/workflows/deploy.yml).
It builds the image for arm64, tests it, pushes it with the commit as its tag, and
deploys the stack. The address of the API is in the summary of the run.

To go back to an older version, revert the changes on `main` and run the workflow again.

The image `latest` is not part of this. `make release-runner` still pushes it, for users
of Docker Hub and for the runner that was made by hand.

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

## Moving production to this stack

The new resources have other names, so they exist beside the old ones. Until step 4 the
website uses the old controller.

1. Deploy. The old runner reads the same profiles, so they must fit it too.
2. Try the new `ApiUrl`, with a good and a damaged FASTQ file. Example:
   `curl -d '{}' <ApiUrl>create-task`.
3. Note the present target of `codfreq-api.hivdb.org`, it is needed to go back:

   ```bash
   aws apigateway get-base-path-mappings --region us-west-2 --domain-name codfreq-api.hivdb.org
   ```

4. When no task is running, point the domain to the new API. The ID is the first
   part of `ApiUrl`. The controller cannot follow tasks that the old one started;
   finished tasks still open, they are in the same bucket.

   ```bash
   aws apigateway update-base-path-mapping --region us-west-2 \
     --domain-name codfreq-api.hivdb.org --base-path '(none)' \
     --patch-operations op=replace,path=/restapiId,value=<ID> op=replace,path=/stage,value=prod
   ```

To go back, run the last command with the values of step 3.

From then on, a deployment changes what the website uses at once.

After some weeks, remove the old function, API and task definition by hand, and
`lambda-controller/*.sh` with the targets `init-controller` and
`deploy-controller` from this repository.
