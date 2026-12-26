# Building for macOS

The releases carry no macOS binary. Install with Homebrew or Cargo (see the [README](README.md#installation)), or build
the program yourself. The Rust toolchain is all you need.

## For the Mac you are on

```bash
git clone https://github.com/eg013ra1n/rustafits
cd rustafits
cargo build --release
# the program is target/release/rustafits
```

## For the other architecture

Apple silicon can build for Intel, and the other way round:

```bash
rustup target add x86_64-apple-darwin          # on an Intel Mac: aarch64-apple-darwin
cargo build --release --target x86_64-apple-darwin
# the program is target/x86_64-apple-darwin/release/rustafits
```

## An archive to hand on

```bash
cd target/release
tar czf rustafits-macos-aarch64.tar.gz rustafits     # x86_64 on an Intel Mac
shasum -a 256 rustafits-macos-aarch64.tar.gz > rustafits-macos-aarch64.tar.gz.sha256
```

Maintainers can add the two files to an existing release:

```bash
gh release upload v<version> rustafits-macos-aarch64.tar.gz rustafits-macos-aarch64.tar.gz.sha256
```
