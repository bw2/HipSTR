IMAGE_NAME = hipstr-bw2:latest
PREFIX = docker.io/weisburd

.PHONY: all build push update_sha

all: build push update_sha

build:
	cd .. && docker build -f docker/Dockerfile -t $(PREFIX)/$(IMAGE_NAME) .

push:
	docker push $(PREFIX)/$(IMAGE_NAME)

# The README names the image by its digest, except before the first push
update_sha:
	docker pull $(PREFIX)/$(IMAGE_NAME) 2>&1 | grep Digest | cut -c 9- > sha256.txt
	grep -qE '^sha256:[0-9a-f]{64}$$' sha256.txt
	DIGEST=$$(cat sha256.txt) perl -pi -e 's{^weisburd/hipstr-bw2(:latest|\@sha256:[0-9a-f]{64})$$}{weisburd/hipstr-bw2\@$$ENV{DIGEST}}' ../README.md
