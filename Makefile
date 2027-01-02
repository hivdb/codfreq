install-dev:
	@uv sync

test:
	@uv run pytest

# Or linux/arm64, which the deployment uses
PLATFORM ?= linux/amd64

build-runner:
	@docker build . --platform $(PLATFORM) -t hivdb/codfreq-runner:latest

# For users of Docker Hub (bin-wrapper/align-all-docker). The workflow "Deploy" deploys CodFreq.
release-runner: build-runner
	@docker push hivdb/codfreq-runner:latest

debug-runner:
	@docker run -it --rm \
		--volume $(PWD)/local:/local:rw \
		--volume ~/.aws:/root/.aws:ro \
		hivdb/codfreq-runner:latest bash

# For example: make cdk-diff ENV=prod ARGS="-c image_tag=<commit>"
cdk-%:
	@test -n "$(ENV)" || (echo "Choose an environment: ENV=prod or ENV=github"; exit 1)
	@test "$*-$(ENV)" != deploy-prod -o -n "$(GITHUB_ACTIONS)" || (echo 'Use the workflow "Deploy" on GitHub'; exit 1)
	@cd cdk && npx --yes aws-cdk@2.1153.0 $* -c env=$(ENV) $(ARGS)

cdk-test:
	@cd cdk && uv run --locked pytest && uv run --locked mypy

.PHONY: cdk-test install-dev test *-runner
