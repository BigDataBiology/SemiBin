# What's New

## Unreleased

## Version 2.6.2

*Released December 7, 2026*

This is a bugfix release. It fixes `multi_easy_bin` crashing at the very end
of the run with `--no-recluster`, stops `multi_easy_bin` from mixing bins left
over from a previous run into the combined `bins/` directory, and makes
`bin_long` reuse the cached marker gene results when rerun in the same output
directory.

### Bug fixes

- `multi_easy_bin --no-recluster` (short reads) crashed with `FileNotFoundError` at the very end of the run, after every sample had been trained and binned, because it looked for the bins in `output_prerecluster_bins/` instead of `output_bins/`. The same crash happened with `--write-pre-reclustering-bins` when a sample produced no bins before reclustering. The clustering step now reports which directory it wrote the bins to, so the two can no longer disagree.
- `multi_easy_bin` never cleared the combined `bins/` directory, so rerunning into the same output directory left bins from the previous run mixed in with the new ones (for example, when the rerun produced fewer bins). The directory is now removed (with a warning) before the new bins are copied in, as was already done for each sample's own bin directories.
- `bin_long` never reused the marker gene results cached in the output directory (`markers.hmmout`): the cache was keyed on the path and modification time of the concatenated contigs FASTA, which is written to a fresh temporary directory on every run. Every rerun therefore repeated ORF finding and `hmmsearch`, and logged a misleading `Inputs to marker calling changed` warning. The cache is now keyed on the contents of that FASTA.

## Version 2.6.1

*Released November 15, 2026*

This is a bugfix release. It fixes `bin_long` running marker gene detection
on a partially written FASTA file, which silently truncated its input on most
filesystems and made the run fail on GPFS-style parallel filesystems. Thanks
to Matthias Bernt for contributing the fix
([#230](https://github.com/BigDataBiology/SemiBin/pull/230)).

### Bug fixes

- `bin_long` concatenated the contigs into a temporary FASTA file and then ran the ORF finder (`prodigal`/`FragGeneScan`) and HMMER on it before closing the file. As those are separate processes, they only saw the bytes that had already been flushed to disk: on most filesystems the input was silently truncated, and on GPFS-style parallel filesystems the file appeared empty and the run aborted with `Running hmmsearch failed: ... 'contigs.faa' is empty or misformatted`. The file is now closed before marker gene detection starts ([#230](https://github.com/BigDataBiology/SemiBin/pull/230); thanks to [Matthias Bernt](https://github.com/bernt-matthias) for diagnosing and fixing this).

## Version 2.6.0

*Released October 14, 2026*

This release updates the minimum requirements (Python 3.11, pandas 3, and
PyTorch 2.4), adds shell tab completion, and fixes several bugs, mostly
around failing early with clear error messages (from external tools, from
`check_install`, and in multi-sample and long-read binning) instead of
crashing later with obscure errors.

### User-visible changes

- SemiBin now requires pandas>=3 and drops support for Python 3.10 (the minimum supported Python version is now 3.11). The deprecated `copy` keyword was removed from internal `pandas.merge()` calls, which pandas 3 flagged as deprecated under its Copy-on-Write model.
- SemiBin now requires PyTorch>=2.4 (previously >=1.13). Older PyTorch builds were compiled against NumPy 1.x and fail with NumPy 2.
- `check-install` is now accepted as a synonym for the `check_install` subcommand.
- Shell tab completion of subcommands and options is now supported via [argcomplete](https://kislyuk.github.io/argcomplete/) (see [installation docs](install.md#shell-tab-completion) for how to enable it). The argument parser is now built by `SemiBin.main.semibin_arg_parser()`, which also makes it possible to generate static completion scripts (for bash, zsh, fish, tcsh, and PowerShell) with [shtab](https://tqdm.github.io/shtab/).

### Bug fixes

- Loading models saved in the old format (SemiBin2 versions before 2.2.0) failed with PyTorch>=2.6 even through the fallback path, as `torch.load()` now defaults to `weights_only=True`. The fallback now passes `weights_only=False` explicitly.
- `multi_easy_bin` and `generate_sequence_features_multi` now check up front whether every sample has at least one contig as long as the must-link threshold. If some do not, the run aborts immediately with a message listing the affected samples (and suggesting to remove them or lower `--ml-threshold`), instead of failing later during training with an obscure error ([#159](https://github.com/BigDataBiology/SemiBin/issues/159), [#164](https://github.com/BigDataBiology/SemiBin/issues/164)). This mirrors the check that `single_easy_bin` has had since 2.4.1.
- If one of the parallel `prodigal` processes failed, the others were left running after SemiBin exited. They are now killed (this also applies if SemiBin is interrupted).
- Errors from external tools are now more informative: SemiBin checks that `bedtools` and `hmmsearch` are installed before calling them (previously, a missing `bedtools` led to a raw Python traceback), and when `prodigal`, `bedtools`, or `hmmsearch` fail, the error message now includes the exit status, the input being processed, and the tool's own error output.
- Fixed a crash (`IndexError`, or `KeyError` when reclustering bins) in marker-gene seed estimation when HMMER hits were found, but none passed the alignment-coverage or minimum-contig-length filters, which can happen on small or low-quality assemblies. This case is now handled like finding no marker genes at all. Similarly, `bin_long` no longer crashes if no marker genes are found.
- `check_install` could report success even though `bedtools` or `hmmsearch` was missing if, additionally, `prodigal` was missing but FragGeneScan was available (and a different `--orf-finder` was selected). Missing dependencies are no longer masked in this case.
- `bin_long` now validates its arguments the same way as `bin`: running it without `--model` or `--environment` (or with both), with a non-existent model file, or with an invalid `--orf-finder` value now fails immediately with a clear error message instead of failing later with an obscure error.

### Documentation fixes

- The instructions for installing with GPU support using conda no longer mix `conda` and `pip` (which did not work reliably, as conda would install its own Pytorch build over the pip one). Instead, they now install `pytorch-gpu` from conda-forge together with SemiBin.
- Fixed stale references to Python 3.10 support (the minimum is now 3.11) and to SemiBin1 defaults in the subcommand reference.

## Version 2.5.0

*Released September 15, 2026*

This is a small release which adds an option to preserve full FASTA headers when concatenating files for multi-sample binning.

### User-visible changes

- `utils.concatenate_fasta()` gains a `keep_full_header` argument: when set, the full FASTA header (any text after the contig ID) is preserved on the renamed, sample-prefixed header instead of being dropped.

## Version 2.4.1

*Released August 04, 2026*

This is a small release which adds an early sanity check on the input contigs so
that single-sample runs with only short contigs fail immediately with an
actionable message.

### User-visible changes

- `single_easy_bin` and `generate_sequence_features_single` now check up front whether any input contig is at least as long as the must-link threshold. If none is, the run aborts immediately with a message reporting the number of contigs, the threshold, and the length of the longest contig, instead of failing later with an obscure error.

## Version 2.4.0

*Released July 18, 2026*

This release drops support for older Python versions (the minimum is now Python
3.10), adds the `install-skills` subcommand and an end-of-run binning summary,
and includes a number of bug fixes and error-message improvements.

### User-visible changes

- Drop support for Python 3.8 and 3.9. The minimum supported Python version is now 3.10.
- Add the `install-skills` subcommand, which installs the agent skill bundled with SemiBin so that coding agents (such as Claude Code) can drive SemiBin2 correctly. By default it installs into a project-local `./.claude/skills`; pass `--user` (or `--global`) to install into the user-wide `$HOME/.claude/skills`, or `--skills-dir` to choose an explicit destination.
- At the end of binning, SemiBin now logs a summary of the results: the number of bins produced, how many contigs and basepairs were binned, how much was left unbinned (split into contigs that passed the length filter but were not binned versus contigs too short to be considered), and the mean/median bin size and contigs-per-bin. It also reminds users that these bins are not quality-controlled and should not be treated as MAGs without further QC (e.g., with CheckM2 and GUNC). This is written to both the console and `SemiBinRun.log`.
- GTDB download: When extracting the GTDB tarball fails, the underlying error is now included in the message instead of a generic "cannot untar the file", making disk-full/permission errors easier to diagnose.

### Bug fixes

- `single_easy_bin`: Fix `--cannot-name` being ignored by the training step. The cannot-link constraint file was written under the user-provided name but read back from a hard-coded `cannot.txt`, so any non-default `--cannot-name` produced a file the trainer never read. The read path is now built from `--cannot-name`.
- `single_easy_bin`: Fix a `TypeError` crash when using `--environment` together with abundance files (`-a`) instead of BAM files. The unsupported combination is now rejected with a clear error message.
- Use `zip(..., strict=True)` for paired-array iterations across clustering, marker handling, and feature generation so that silent length-mismatch bugs raise immediately.
- Fix several broken error messages: a missing space that merged two sentences in `check_install`, an unreadable shape-mismatch message for `--train-from-many` training (it now reports the expected and actual column counts), and the pretrained-model error now reads "can only be used for single-sample binning".
- Fatal errors are now emitted through the logger instead of being written directly to `stderr`. This means they are timestamped and captured in `SemiBinRun.log` (previously, the reason a run aborted was often missing from the log file). Logged error messages also no longer carry a redundant "Error:" prefix or a trailing blank line.

### Packaging

- Fix setuptools build warnings. The `pyproject.toml` now uses an SPDX `license = "MIT"` expression (instead of the deprecated license table and license classifier) and explicitly declares the `SemiBin.models` and `SemiBin.skills` data directories as packages, silencing the "package would be ignored" warnings.

## Version 2.3.0

*Released May 26, 2026*

This release bundles a large number of bug fixes (several of which fix silent
correctness issues in training and clustering), removes the deprecated
`SemiBin1` command, and includes many documentation improvements.

### User-visible changes

- Remove `SemiBin1`. Only `SemiBin2` is shipped now; if you have old scripts that still call `SemiBin1`, they will need to be updated.
- Accept `hybrid` as a synonym for `long_read` in `--sequencing-type` ([#216](https://github.com/BigDataBiology/SemiBin/issues/216))
- Remove `--environment` parameter when learning a new model ([#218](https://github.com/BigDataBiology/SemiBin/issues/218))
- `check_install`: now also looks for `samtools` and reports it (in verbose mode) when missing. This is a soft check: missing `samtools` does not cause `check_install` to fail, since `samtools` is only required for CRAM input.
- `--allow-missing-mmseqs2` is now marked as deprecated in the help text (the option is already a no-op since `mmseqs2` is no longer required by `check_install`).
- Data-generation log message now distinguishes between generating training data and generating features for inference with a pretrained model ([#219](https://github.com/BigDataBiology/SemiBin/pull/219))
- Add Python 3.14 to the supported/tested Python versions (SemiBin now runs on Python 3.8–3.14)
- Add the missing `COPYING.MIT` license file ([#214](https://github.com/BigDataBiology/SemiBin/issues/214))

### Bug fixes

- `single_easy_bin`: fix `AttributeError: 'Namespace' object has no attribute 'training_type'` when running with abundance files (`-a`) instead of BAM files. `set_training_type()` was only invoked on the BAM path, so the abundance-based single-sample workflow crashed before doing any work.
- Semi-supervised training: fix wrong input in the unlabeled contrastive-learning branch. The second argument to `model.forward()` was `unlabeled_train_input1` instead of `unlabeled_train_input2`, meaning both branches received identical data and the unlabeled-pair contrastive signal was being silently discarded.
- Long-read clustering: clip zero depth values before `np.log`. Zero depth (no reads mapped) was producing `-inf` values, silently corrupting the embedding used for DBSCAN clustering.
- Multi-sample binning: fix `split_data` matching sample names that are prefixes of others (e.g., `S1` matching `S10:contig`). Now uses `str.startswith()` rather than `str.contains()`.
- Marker calling: validate the cached `markers.hmmout` against an input fingerprint (FASTA size/mtime, `binned_length`, ORF finder) before reusing it. Previously, reruns into an existing output directory could silently reuse stale marker calls from a different input or different parameters. On mismatch a warning is logged and markers are recomputed.
- Long-read binning: remove stale output bins from previous runs before writing new results (previously, rerunning into the same output directory with fewer bins left old FASTA files behind).
- Empty FASTA inputs now fail cleanly with `Input file ... is empty. Please check inputs.` instead of crashing with `ZeroDivisionError` (single-sample paths) or `ValueError: attempt to get argmax of an empty sequence` (multi-sample paths).
- ORF finding: fix prodigal errors being silently ignored.
- `model_load`: raise a clear `ValueError` for unknown model names instead of an `UnboundLocalError`.
- `check_install`: fix incorrect logic when checking for `prodigal`.
- Several minor error-message and validation improvements in `utils.py` and `main.py`.

### Documentation fixes

- Fix outdated output descriptions in `docs/output.md` (default model type, missing `bins_info.tsv`/`contig_bins.tsv`, clarify `output_bins` is the final output)
- Fix wrong `split_contigs` output filename in README strobealign-aemb example (`split.fa` → `split_contigs.fna.gz`)
- Fix `docs/aemb.md` description of `split_contigs.fna.gz` contents (only split halves, not originals) and an undefined variable in the helper script
- Remove references to `--mode` and `--training-type` flags no longer accepted by SemiBin2 in `docs/subcommands.md`
- Update `docs/semibin2.md` and `docs/index.md` to reflect that only `SemiBin2` is installed since v2.2
- Clarify `-b`/`-a` are alternatives (not both required) in `docs/subcommands.md` for `single_easy_bin`, `generate_sequence_features_single`, and `generate_sequence_features_multi`
- Fix `docs/generate.md` path from `scripts/` to `script/`
- Clarify Prodigal is optional in `docs/install.md`; add `samtools` to the source-install dependency list
- Fix step numbering in `docs/usage.md` (steps went 1, 3, 4 → now 1, 2, 3)
- Make it more prominent in the FAQ and usage docs how to handle hybrid (long+short) data
- Fix Python version ranges in README and install docs
- Fix truncated help text for `--random-seed`
- Fix wrong DOI for SemiBin2 in `CITATION.md`
- Remove incorrect `--depth-metabat2` mention from `generate_sequence_features_single` docs
- Remove duplicate HMMER entry and fix malformed Bedtools URL in README
- Many other smaller documentation corrections (typos, grammar, broken links, incorrect option names)

### Internal improvements

- Self-supervised training reads each input CSV once instead of every epoch.
- Fix unclosed file handle in `run_prodigal`.
- Remove unused `pyyaml` dependency.
- Avoid naked `except:` clauses (better error reporting and easier debugging).
- Write validation errors to the log file (not just to stderr).
- Various small refactors and additional type annotations.

## Version 2.2.1

*Released Dec 7, 2025*

### User-visible changes

- Add support for `SEMIBIN_DEBUG` environment variable to enable debug logging (overrides command line flags)

### Internal improvements and bugfixes

- Fix for newer version of igraph ([#208](https://github.com/BigDataBiology/SemiBin/issues/208))


## Version 2.2.0

*Released Mar 20, 2025*

This is a maintenance release with many small improvement rather than a single big new feature. Upgrading is recommended, but not crucial.

### User-visible changes
- Remove `SemiBin` command. Only `SemiBin1` and `SemiBin2` are available (and `SemiBin1` is deprecated). The only reason to use `SemiBin1` is if you have old scripts that use it. It will be removed in the next release.
- Better logging: Always log to file in DEBUG level and log command-line arguments. Print version number in logs.
- Better error messages in several instances
- check_install: Prints out information on the GPU

### Deprecations
- SemiBin: Deprecate `--prodigal-output-faa` argument
- No longer check for `mmseqs` in `check_install` (it is not a hard requirement)

### Internal improvements and bugfixes
- Respect the number of threads requested better ([#140](https://github.com/BigDataBiology/SemiBin/issues/140))
- SemiBin: Better method to save the model which is more compatible with newer versions of PyTorch. Added a subcommand to update old models to the new format (`update_model`)
- SemiBin: Switch to pixi for testing (and recommend it in the README/[installation](install.md) instructions)
- Convert to `pyproject.toml` instead of `setup.py`
- Do not fail if no bins are produced ([#170](https://github.com/BigDataBiology/SemiBin/issues/170) &amp; [#173](https://github.com/BigDataBiology/SemiBin/issues/173))

## Version 2.1.0

*Released Mar 6, 2024*

Main new feature is adding support for using output of strobealign-aemb.

Use of the `SemiBin` command (instead of `SemiBin2`) will continue to work, but
print a warning and set a delay to ask users to upgrade.

### User-visible changes

- Support running SemiBin with [strobealign-aemb](https://github.com/ksahlin/strobealign/releases/tag/v0.13.0) (`--abundance`/`-a`)
- Add `citation` subcommand
- Introduce separate `SemiBin1` command as use of `SemiBin` is now deprecated and will trigger a warning

### Internal improvements
- Code simplification and refactor
- deprecation: Deprecate --orf-finder=fraggenescan option
- Update abundance normalization

### Bugfixes
- SemiBin: do not use more processes than can be taken advantage of [#155](https://github.com/BigDataBiology/SemiBin/issues/155)

## Version 2.0.2

*Released Oct 31, 2023*

### Bugfix release

Fixes issue with `multi_easy_bin --write-pre-reclustering-bins` [#128 on GH](https://github.com/BigDataBiology/SemiBin/issues/128#issuecomment-1784742272)

## Version 2.0.1

*Released Oct 21, 2023*

This is a bugfix release for _version 2.0.0_.

## Version 2.0.0

*Released Oct 20, 2023*

### User-visible changes

- Running SemiBin now writes a log file in the output directory
- The `concatenate_fasta` subcommand now supports compression
- Adds `bin_short` subcommand as alias for `bin` (by analogy with `bin_long`)


## Version 1.5.1 (SemiBin2 beta)

*Released Mar 7, 2023*

### Bugfixes

- Fix use of `--no-recluster` with multi_easy_bin ([#128](https://github.com/BigDataBiology/SemiBin/issues/128)).

## Version 1.5.0 (SemiBin2 beta)

*Released Jan 17, 2023*

Big change is the addition of a `SemiBin2` script, which is still experimental, but should be a slightly nicer interface.
See [[upgrading to SemiBin2](semibin2.md)]

### User-visible improvements

- Added a new option for ORF finding, called `fast-naive` which is an internal very fast implementation.
- Added the possibility of bypassing ORF finding altogether by providing prodigal outputs directly (or any other gene prediction in the right format)
- Command line argument checking is more exhaustive instead of exiting at first error
- Added `--quiet` flag to reduce the amount of output printed
- Better `--help` (group required arguments separately)
- Add `--output-compression` option to compress outputs
- Add `--tag-output` option which allows for control of the output filenames (and also makes the anvi'o compatible — see discussion at [#123](https://github.com/BigDataBiology/SemiBin/issues/123).
- Add contig->bin mapping table ([#123](https://github.com/BigDataBiology/SemiBin/issues/123))
- `SemiBin.main.main1` and `SemiBin.main.main2` can now be called as a function with command line arguments (`main1` corresponds to _SemiBin1_ and `main2` corresponds to _SemiBin2_)

```python
import SemiBin.main

...

SemiBin.main.main2(['single_easy_bin', '--input-fasta', ...])
```

## Version 1.4.0: long reads binning!

*Released December 15, 2022*

Big change is the added binning algorithm for assemblies from long-read datasets.

The overall structure of the pipeline is still similar to what was [manuscript](https://www.nature.com/articles/s41467-022-29843-y), but when clustering, it does not use infomap, but another procedure (an iterative version of DBSCAN).

Use the flag `--sequencing-type=long_read` to enable an alternative clustering that works better with long reads.

### Other user-visible improvements

- Better error checking at multiple steps in the pipeline so that processes that will crash are caught as early as possible
- Add `--allow-missing-mmseqs2` flag to `check_install` subcommand (eventually, self-supervision will be the default and mmseqs2 will be an optional dependency)

### Command line parameter deprecations

The previous arguments should continue to work, but going forward, the newer arguments are probably a better API.

- Selecting self-supervised learning is now done with the `--self-supervised` flag (instead of `--training-type=self`)
- Training from multiple samples is now enabled with the `--train-from-many` flag (instead of `--mode=several`)

### Bugfixes

- The output table sometimes had the wrong path in `v1.3`. This has been fixed
- Prodigal is now run in a more robust manner when using multiple threads ([#106](https://github.com/BigDataBiology/SemiBin/issues/106))

## Version 1.3.1

*Release December 9, 2022*

### Bugfixes

- Made `--training-type` argument optional (defaults to `semi` to keep backwards compatibility)


## Version 1.3.0

*Released November 4 2022*

### User visible improvements

- Added _self-supervised learning mode_ (see [[Training SemiBin models](training.md)] for more details)

### Bugfixes

- Fix output table to contain correct paths
- Fix mispelling in argument name `--epochs` (the old variation, `--epoches` is still accepted for backwards compatibility, but should be considered deprecated)

## Version 1.2.0

*Released October 19 2022*

### User visible improvements

- Pretrained model from chicken caecum (contributed by [Florian Plaza Oñate](https://scholar.google.com/citations?hl=zh-CN&user=-gE5y_4AAAAJ&view_op=list_works&sortby=pubdate))
- Output table with basic information on bins (including N50 & L50)
- When reclustering is used (default), output the unreclusted bins into a directory called `output_prerecluster_bins`
- Added `--verbose` flag and silenced some of the output when it is not used
- Use coloredlogs (if package is available)

## Version 1.1.1

*Released September 27 2022*

### Bugfixes

- Completely remove use of `atomicwrites` package ([#97](https://github.com/BigDataBiology/SemiBin/issues/97))

## Version 1.1.0

*Released September 21 2022*

### User-visible improvements

- Support .cram format input ([#104](https://github.com/BigDataBiology/SemiBin/issues/104))
- Support using depth file from Metabat2 ([#103](https://github.com/BigDataBiology/SemiBin/issues/103))
- More flexible specification of prebuilt models (case insensitive, normalize `-` and `_`)
- Better output message when no bins are produced

### Bugfixes

- Fix bug using `atomicwrite` on certain network filesystems ([#97](https://github.com/BigDataBiology/SemiBin/issues/97))

### Internal improvements

- Remove torch version restriction (and test on Python 3.10)


## Version 1.0.3

*Released August 3 2022*

### Bugfixes

- Fix coverage parsing when value is not an integer ([#103](https://github.com/BigDataBiology/SemiBin/issues/103))
- Fix multi_easy_bin with taxonomy file given on the command line (see discussion at [#102](https://github.com/BigDataBiology/SemiBin/issues/102))


## Version 1.0.2

*Released July 8 2022*

### Bugfixes

- Fix ([#93](https://github.com/BigDataBiology/SemiBin/issues/93)) more
  thoroughly ([#101](https://github.com/BigDataBiology/SemiBin/issues/101))

## Version 1.0.1

*Released May 9 2022*

### Bugfixes

- Fix edge case when calling prodigal with more threads than contigs
  ([#93](https://github.com/BigDataBiology/SemiBin/issues/93))

## Version 1.0.0

*Released April 29 2022*

This coincides with the publication of the
[manuscript](https://www.nature.com/articles/s41467-022-29843-y).

### User-visible improvements

- More balanced file split when calling prodigal in parallel should take better advantage of multiple threads
- Fix bug when long stretches of Ns are present ([#87](https://github.com/BigDataBiology/SemiBin/issues/87)]
- Better error messages
  ([#90](https://github.com/BigDataBiology/SemiBin/issues/90) &amp;
   [#91](https://github.com/BigDataBiology/SemiBin/issues/91)])

### Bugfixes

- Fix bugs in training from multiple samples
- Fix bug in incorporating CAT results

## Version 0.7

*Released March 2 2022*

This release solves [issues running on Mac OS X](https://github.com/BigDataBiology/SemiBin/issues/77).

### User-visible improvements

- Improved `check_install` command: it now prints out paths and correctly handles optionality of FragGeneScan/prodigal
- Add `concatenate_fasta` command to combine fasta files for multi-sample binning
- Add option `--tmpdir` to set temporary directory
- Substitute FragGeneScan with Prodigal (FragGeneScan can still be used with `--orf-finder` parameter). FragGeneScan caused issues, especially on Mac OSX

### Internal improvements
- Reuse `markers.hmmout` file to make the training from several samples faster

## Version 0.6

*Released February 7 2022*

### User-visible improvements
- Provide pretrained models from soil, cat gut, human oral,pig gut, mouse gut,
  built environment, wastewater and global (training from all samples).
- Users can now pass in the output of running mmseqs2 directly and SemiBin will
  use that instead of calling mmseqs itself (use option
  `--taxonomy-annotation-table`).
- The subcommand to generate cannot links is now called
  `generate_cannot_links`. The old name (`predict_taxonomy`) is kept as a
  deprecated alias.
- Similarly, sequence features (_k_-mer and abundance) are generated using the
  commands `generate_sequence_features_single` and
  `generate_sequence_features_multi` (for single- and multi-sample modes,
  respectively). The old names (`generate_data_single`/`generate_data_multi`)
  are kept as deprecated aliases.
- Add `check_install` command and run `check_install` before easy command

### Bugfixes
- Fix bug with non-standard characters in sample names (#68).

## Version 0.5

*Released January 7 2022*

### User-visible improvements
- Reclustering is now the default (use `--no-recluster` to disable it; the
  option `--recluster` is deprecated and ignored) as the computational costs
  are much lower
- GTDB lazy downloading is now performed even if a non-standard directory is
  used
- The [CACHEDIR.TAG](https://bford.info/cachedir/) protocol was implemented
  (this is supported by several tools that perform tasks such as backups).

### Bugfixes
- Fix bug with `--min-len` (minimal length). Previously, only contigs greater
  than the given minimal length were used (instead of greater-equal to the
  minimal length).
- GTDB downloading was inconsistent in a few instances which have been fixed

### Internal improvements
- Much more efficient code (including lower memory usage) for binning,
  especially if a pretrained model is used. As an example, using a
  deeply-sequenced ocean sample, generating the data (`generate_data_single`
  step) goes down from 14 to 9 minutes; while binning (`bin` step, using
  `--recluster`) goes down from 10m17s (using 20GB of RAM, at peak) to 4m33
  (using 4.5 GB, at peak). Thus total time from BAM file to bins went down from
  25 to 14 minutes (using 4 threads) and peak RAM is now 4.5GB, making it
  usable on a typical laptop.

## Version 0.4.0

*Released 27 October 2021*

### User-visible improvements
- Add support for `.xz` FASTA files as input

### Internal improvements
- Removed BioPython dependency

### Bug fixes
- Fix bug when uncompressing FASTA files ([#42](https://github.com/BigDataBiology/SemiBin/issues/42))
- Fix bug when splitting data

## Version 0.3

*Released 10 August 2021*

### User-visible improvements
- Support training from several samples
- Remove `output_bin_path` if `output_bin_path` exists
- Make several internal parameters configuable: (1) minimum length of contigs to bin (`--min-len` parameter); (2) minimum length of contigs to break up in order to generate _must-link_ constraints (`--ml-threshold` parameter); (3) the ratio of the number of base pairs of contigs between 1000-2500 bp smaller than this value, the minimal length will be set as 1000bp, otherwise 2500bp (`--ratio` parameter).
- Add `-p` argument for `predict_taxonomy` mode

### Internal improvements
- Better code overall
- Fix `np.concatenate` warning
- Remove redundant matrix when clustering
- Better pretrained models
- Faster calculating dapth using Numpy
- Use correct number of threads in `kneighbors_graph()`

### Bugfixes

- Respect number of threads (`-p` argument) when training [(issue 34)](https://github.com/BigDataBiology/SemiBin/issues/34)

## Version 0.2

*Release 27 May 2021*

### User-visible improvements
- Change name to `SemiBin`
- Add support for training with several samples
- Test with Python 3.9
- Download mmseqs database with `--remove-tmp-file 1`
- Better output names
- Fix bugs when paths have spaces
- Fix installation issues by listing all the dependencies
- Add `download_GTDB` command
- Add `--recluster` option
- Add `--environment` option
- Add `--mode` option

### Internal improvements
- All around more robust code by including more error checking &amp; testing
- Better built-in models

## Version 0.1.1

*Released 21 March 2021*

**Bugfix release** fixing an issue with `minfasta-kbs`

## Version 0.1

*Released 21 March 2021*

- First release: testing version

