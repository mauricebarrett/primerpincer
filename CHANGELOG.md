# Changelog

All notable changes to `primerpincer` are documented here.

## [0.9.2](https://github.com/mauricebarrett/primerpincer/compare/v0.9.1...v0.9.2) - 2026-12-31

### Fixed

- compare both strand orientations and add benchmark suite

## [0.9.1](https://github.com/mauricebarrett/primerpincer/compare/v0.9.0...v0.9.1) - 2026-12-18

### Added

- add FASTA support and expose feature-gated library API

### Other

- Merge pull request #5 from mauricebarrett/refactor/lean-sassy-v0.3

## [0.9.0](https://github.com/mauricebarrett/primerpincer/compare/v0.8.0...v0.9.0) - 2026-11-30

### Added

- [**breaking**] upgrade to sassy 0.3.1, lean codebase, add auto compression, and migrate to release-plz

### Other

- update README to specify lengths of marker gene regions for third-generation sequencing
- update README to reflect new Paraseq documentation link for multi-threaded FASTQ processing
- update README with new command-line options for compression, width, minimum and maximum sizes, and quality filtering
# [0.8.0](https://github.com/mauricebarrett/primerpincer/compare/v0.7.0...v0.8.0) (2025-11-21)


### Features

* add minimum average quality filtering to primer trimming process ([f0a7305](https://github.com/mauricebarrett/primerpincer/commit/f0a7305adb5d74cf69cebb6d2b4f47cf9880112c))

# [0.7.0](https://github.com/mauricebarrett/primerpincer/compare/v0.6.1...v0.7.0) (2025-11-16)


### Features

* implement AmpliconRecordProcessor for primer trimming with size filtering ([e5e61a7](https://github.com/mauricebarrett/primerpincer/commit/e5e61a7d2601bf52787f79de5e5361e9e947a5be))

## [0.6.1](https://github.com/mauricebarrett/primerpincer/compare/v0.6.0...v0.6.1) (2025-11-14)


### Bug Fixes

* correct typo in documentation for pattern matching algorithm ([0aa64ae](https://github.com/mauricebarrett/primerpincer/commit/0aa64ae00af57545c544e5f2164654619b4ff678))

# [0.6.0](https://github.com/mauricebarrett/primerpincer/compare/v0.5.0...v0.6.0) (2025-11-14)


### Features

* added the option to determine compression format with niffler ([1303e4b](https://github.com/mauricebarrett/primerpincer/commit/1303e4ba6c9be6f3dd0d0b3fccc6cca21436a6a4))
* added the option to determine compression format with niffler ([3780535](https://github.com/mauricebarrett/primerpincer/commit/37805359c9fd595d25aa72e0c209d32d2010413b))
* added the option to determine compression format with niffler ([8c5c3d3](https://github.com/mauricebarrett/primerpincer/commit/8c5c3d37c989870a045cf158ef41c099e3793ba6))
* added the option to determine compression format with niffler ([8912f5f](https://github.com/mauricebarrett/primerpincer/commit/8912f5ff08f0a433ee17a6f24810d4f2318fd84d))

# [0.5.0](https://github.com/mauricebarrett/primerpincer/compare/v0.4.1...v0.5.0) (2025-11-12)


### Features

* add scalar feature to sassy for easier installation without RUSTFLAGS ([4f1609d](https://github.com/mauricebarrett/primerpincer/commit/4f1609d433fc4d5d83817af75a42dcde5c43c969))

## [0.4.1](https://github.com/mauricebarrett/primerpincer/compare/v0.4.0...v0.4.1) (2025-11-12)


### Bug Fixes

* Correct author email format in Cargo.toml ([ef71ee4](https://github.com/mauricebarrett/primerpincer/commit/ef71ee462a8e9faecc65d0fe23d3bd84ab7487b1))

# [0.4.0](https://github.com/mauricebarrett/primerpincer/compare/v0.3.0...v0.4.0) (2025-11-12)


### Features

* Enhance primer processing with expanded primer support and niffler integration ([26b9a0d](https://github.com/mauricebarrett/primerpincer/commit/26b9a0d615637ea38b05fd46c8d0293400c198d7))

# [0.3.0](https://github.com/mauricebarrett/primerpincer/compare/v0.2.0...v0.3.0) (2025-11-08)


### Features

* Add BNDM algorithm for exact primer matching and enhance Myers caching ([f4d816a](https://github.com/mauricebarrett/primerpincer/commit/f4d816a3a2690736f6b093a1fbdcb75364dc47c3))

# [0.2.0](https://github.com/mauricebarrett/primerpincer/compare/v0.1.0...v0.2.0) (2025-11-07)


### Features

* Display version information in CLI output ([f3e526e](https://github.com/mauricebarrett/primerpincer/commit/f3e526e6f96148246ab16cbed3a8c908ff27d7ad))

# 1.0.0 (2025-11-07)


### Features

* Enhance primer trimming functionality and support for compressed FASTQ files ([51caca6](https://github.com/mauricebarrett/primerpincer/commit/51caca68320bc38c61d9ecc39d681791173c22e3))
* Introduce algorithm selection for primer matching in CLI ([61ea452](https://github.com/mauricebarrett/primerpincer/commit/61ea452609a2a2f24edf75da825eabe6082eea01))
