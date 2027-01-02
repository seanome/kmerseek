IMAGE ?= kmerseek
VERSION ?= $(shell grep '^version' Cargo.toml | head -1 | sed 's/.*"\(.*\)".*/\1/')

all: build

.PHONY: all build clean test install docker-build docker-push

build:
	cargo build --release --no-default-features

clean:
	rm -rf tests/testdata/fasta/*sig.zip*
	rm -rf tests/testdata/fasta/*manysketch.csv

# The command-line tests run target/debug/kmerseek, which `cargo test --lib` does not build.
# --examples makes the build use the tests' dependency features, so RocksDB compiles once.
test: clean
	cargo build --no-default-features --bins --examples
	cargo test --no-default-features --lib --bins -- --test-threads=2

# --locked on both lines: with an out-of-date Cargo.lock, `cargo build --locked` stops, but
# `cargo install --locked` picks new versions without a message (cargo 1.89). The install
# reuses what the first line compiled.
install:
	cargo build --release --locked --no-default-features
	cargo install --path . --locked --no-default-features

docker-build:
	docker build -t $(IMAGE):$(VERSION) -t $(IMAGE):latest .

docker-push:
	docker push $(IMAGE):$(VERSION)
	docker push $(IMAGE):latest
