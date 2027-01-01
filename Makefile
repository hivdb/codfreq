install-dev:
	@uv sync

test:
	@uv run pytest

login-ecr:
	@aws ecr get-login-password --region us-west-2 | docker login \
		--username AWS \
		--password-stdin 931437602538.dkr.ecr.us-west-2.amazonaws.com

# fastp and minimap2 are only downloaded for x86-64
build-runner:
	@docker build . --platform linux/amd64 -t hivdb/codfreq-runner:latest

release-runner: build-runner login-ecr deploy-profiles
	@docker push hivdb/codfreq-runner:latest
	@docker tag hivdb/codfreq-runner:latest 931437602538.dkr.ecr.us-west-2.amazonaws.com/hivdb/codfreq-runner:latest
	@docker push 931437602538.dkr.ecr.us-west-2.amazonaws.com/hivdb/codfreq-runner:latest

# For an image that production does not use: make push-runner TAG=staging
push-runner: build-runner login-ecr
	@test -n "$(TAG)" -a "$(TAG)" != latest || (echo "Choose a tag other than latest: TAG=staging"; exit 1)
	@docker tag hivdb/codfreq-runner:latest 931437602538.dkr.ecr.us-west-2.amazonaws.com/hivdb/codfreq-runner:$(TAG)
	@docker push 931437602538.dkr.ecr.us-west-2.amazonaws.com/hivdb/codfreq-runner:$(TAG)

build-controller:
	@mkdir -p build
	@rm build/codfreq-controller.zip 2>/dev/null || true
	@zip -j build/codfreq-controller.zip lambda-controller/main.py

init-controller: build-controller
	@lambda-controller/init_lambda.sh fileb://$(realpath build/codfreq-controller.zip)

deploy-controller: build-controller
	@lambda-controller/update_lambda.sh fileb://$(realpath build/codfreq-controller.zip)

syncrefs:
	@aws s3 sync refs s3://codfreq-assets.hivdb.org/refs

debug-runner:
	@docker run -it --rm \
		--volume $(PWD)/local:/local:rw \
		--volume ~/.aws:/root/.aws:ro \
		hivdb/codfreq-runner:latest bash

deploy-profiles:
	@aws s3 sync profiles s3://codfreq-assets.hivdb.org/profiles --delete

# For example: make cdk-deploy ENV=staging ARGS="-c image_tag=v0.4.0"
cdk-%:
	@test -n "$(ENV)" || (echo "Choose an environment: ENV=staging or ENV=prod"; exit 1)
	@cd cdk && npx --yes aws-cdk@2 $* -c env=$(ENV) $(ARGS)

cdk-test:
	@cd cdk && uv run --locked pytest && uv run --locked mypy

.PHONY: cdk-test install-dev test login-ecr *-runner *-controller deploy-profiles
