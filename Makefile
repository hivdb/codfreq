install-dev:
	@uv sync

test:
	@uv run pytest

login-ecr:
	@aws ecr get-login-password --region us-west-2 | docker login \
		--username AWS \
		--password-stdin 931437602538.dkr.ecr.us-west-2.amazonaws.com

# Or linux/arm64. The task definition of production is for amd64.
PLATFORM ?= linux/amd64

build-runner:
	@docker build . --platform $(PLATFORM) -t hivdb/codfreq-runner:latest

release-runner: build-runner login-ecr deploy-profiles
	@docker push hivdb/codfreq-runner:latest
	@docker tag hivdb/codfreq-runner:latest 931437602538.dkr.ecr.us-west-2.amazonaws.com/hivdb/codfreq-runner:latest
	@docker push 931437602538.dkr.ecr.us-west-2.amazonaws.com/hivdb/codfreq-runner:latest

build-controller:
	@mkdir -p build
	@rm build/codfreq-controller.zip 2>/dev/null || true
	@zip -j build/codfreq-controller.zip lambda-controller/main.py

init-controller: build-controller
	@lambda-controller/init_lambda.sh fileb://$(realpath build/codfreq-controller.zip)

deploy-controller: build-controller
	@lambda-controller/update_lambda.sh fileb://$(realpath build/codfreq-controller.zip)

debug-runner:
	@docker run -it --rm \
		--volume $(PWD)/local:/local:rw \
		--volume ~/.aws:/root/.aws:ro \
		hivdb/codfreq-runner:latest bash

deploy-profiles:
	@aws s3 sync profiles s3://codfreq-assets.hivdb.org/profiles --delete

# For example: make cdk-diff ENV=staging ARGS="-c image_tag=<commit>"
cdk-%:
	@test -n "$(ENV)" || (echo "Choose an environment: ENV=staging, ENV=prod or ENV=github"; exit 1)
	@cd cdk && npx --yes aws-cdk@2.1153.0 $* -c env=$(ENV) $(ARGS)

cdk-test:
	@cd cdk && uv run --locked pytest && uv run --locked mypy

.PHONY: cdk-test install-dev test login-ecr *-runner *-controller deploy-profiles
