# Deployment

A [CDK](https://docs.aws.amazon.com/cdk/v2/guide/) stack with both parts of CodFreq:

- the controller: API Gateway and a Lambda function (`lambda-controller/main.py`, Python 3.13);
- the runner: the Fargate task definition of the Docker image.

Each environment is a file in `environments/`. The stack only refers to the
bucket, the ECS cluster, the network and the image repository. It never creates,
changes or deletes them.

## Commands

Needed: `uv`, Node.js and AWS credentials. Run in the root folder:

```bash
make cdk-diff ENV=staging      # what would change
make cdk-deploy ENV=staging
make cdk-test
```

Every setting can be replaced for one deployment:

```bash
make cdk-deploy ENV=staging ARGS="-c image_tag=v0.4.0 -c runner_cpu=8192"
```

The controller starts the exact revision of the task definition that was deployed
with it. With the tag `latest`, a new image is used without a deployment. With a
fixed tag, a deployment of the previous tag brings back the old version.

## Before the first deployment

1. Prepare the account, once: `npx aws-cdk@2 bootstrap aws://<account>/us-west-2`.
2. `runner_cpu`, `runner_memory` and `runner_disk` in `environments/` are **not
   copied from production**. Compare them with the current values:

   ```bash
   aws ecs describe-task-definition --region us-west-2 --task-definition codfreq-runner \
     --query 'taskDefinition.[cpu,memory,ephemeralStorage]'
   ```

   Without `ephemeralStorage`, the current runner has 20 GiB. A stack needs at least 21.

## Moving production to this stack

The new resources have other names, so they exist beside the old ones.

1. `make cdk-deploy ENV=staging` and try the `ApiUrl` that it prints, with a good
   and a damaged FASTQ file. Example: `curl -d '{}' <ApiUrl>create-task`.
2. `make cdk-deploy ENV=prod`. The website still uses the old controller.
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

After some weeks, remove the old function, API and task definition by hand, and
`lambda-controller/*.sh` with the targets `init-controller` and
`deploy-controller` from this repository.
