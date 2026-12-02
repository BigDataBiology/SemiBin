# PYTHON_ARGCOMPLETE_OK
import argparse
import logging
import os
from os import path
import multiprocessing as mp
import subprocess
from .atomicwrite import atomic_write
import shutil
import sys
from itertools import groupby
from . import utils
from .utils import validate_normalize_args, get_must_link_threshold, generate_cannot_link, \
    set_random_seed, load_fasta, split_data, get_model_path, maybe_crams2bams
from .generate_coverage import generate_cov, combine_cov, generate_cov_from_abundances
from .generate_kmer import generate_kmer_features_from_fasta
from .fasta import fasta_iter
from .semibin_version import __version__

Pool = mp.get_context('spawn').Pool


def semibin_arg_parser():
    parser = argparse.ArgumentParser(formatter_class=argparse.ArgumentDefaultsHelpFormatter,
                                    description='Neural network-based binning of metagenomic contigs',
                                    epilog='For more information, see https://semibin.readthedocs.io/en/latest/subcommands/')

    parser.add_argument('-v',
                        '-V',
                        '--version',
                        action='version',
                        version=__version__,
                        help='Print the version number')

    verbosity = parser.add_mutually_exclusive_group()
    verbosity.add_argument('--verbose',
                   required=False,
                   help='Verbose output',
                   dest='verbose',
                   action='store_true', )

    verbosity.add_argument('--quiet', '-q',
                        required=False,
                        help='Quiet output',
                        dest='quiet',
                        action='store_true', )
    subparsers = parser.add_subparsers(title='SemiBin subcommands',
                                       dest='cmd',
                                       metavar='')

    single_easy_bin = subparsers.add_parser('single_easy_bin',
                                            help='Bin contigs (single or co-assembly) using one command.')

    multi_easy_bin = subparsers.add_parser('multi_easy_bin',
                                            help='Bin contigs (multi-sample mode) using one command.')


    generate_sequence_features_single = subparsers.add_parser('generate_sequence_features_single',
                                            help='Generate sequence features (kmer and abundance) as training data'
                                                  ' for (semi/self)-supervised deep learning model training (single or co-assembly mode).'
                                                  ' This will produce the data.csv and data_split.csv files.'
                                                  )

    generate_sequence_features_single.add_argument('--kmer',
                                                   required=False,
                                                   help='Just output data.csv with k-mer features.',
                                                   dest='kmer',
                                                   action='store_true',)



    generate_sequence_features_multi = subparsers.add_parser('generate_sequence_features_multi',
                                            help='Generate sequence features (kmer and abundance) as training data'
                                                  ' for (semi/self)-supervised deep learning model training (multi-sample mode).'
                                                  ' This will produce the data.csv and data_split.csv files.'
                                                  )


    check_install = subparsers.add_parser('check_install', aliases=['check-install'], help = 'Check whether required dependencies are present.')

    check_install.add_argument('--allow-missing-mmseqs2',
            required=False,
            help='(Deprecated, no-op) Do not fail if MMSeqs2 is not found. MMSeqs2 is required for semi-supervised learning, but not self-supervised learning.',
            dest='allow_missing_mmseqs2',
            default=True,
            action='store_true', )

    concatenate_fasta = subparsers.add_parser('concatenate_fasta', help = 'concatenate fasta files for multi-sample binning')

    concatenate_fasta.add_argument('-i', '--input-fasta',
                   required=True,
                   nargs='*',
                   help='Path to the input fasta file.',
                   dest='contig_fasta',
                   default=None, )

    concatenate_fasta.add_argument('-o', '--output',
                        required=True,
                        help='Output directory (will be created if non-existent)',
                        dest='output',
                        default=None
                        )


    split_contigs = subparsers.add_parser('split_contigs',
                                          help = 'Split contigs to generate data (only for strobealign-aemb pipeline)')

    split_contigs.add_argument('-i', '--input-fasta',
                   required=True,
                   help='Path to the input fasta file.',
                   dest='contig_fasta',
                   default=None, )

    split_contigs.add_argument('-o', '--output',
                        required=True,
                        help='Output directory (will be created if non-existent)',
                        dest='output',
                        default=None
                        )

    update_model = subparsers.add_parser('update_model',)
    update_model.add_argument('-m', '--model',
                        required=True,
                        help='Path to the trained deep learning model.',
                        dest='model_path',
                        default=None,
                        )
    update_model.add_argument('-o', '--output',
                        required=True,
                        help='Output file',
                        dest='output',
                        default=None,
                        )

    for p in [concatenate_fasta, split_contigs]:
        p.add_argument('-m', '--min-len',
                        required=False,
                        type=int,
                        help='Discard sequences below this length (default:0)',
                        default=0,
                        dest='min_len')


    training_self = subparsers.add_parser('train_self',
                                          help = 'Train the model with self-supervised learning')

    binning = subparsers.add_parser('bin', aliases=['bin_short'],
                                    help='Group the contigs into bins.')

    binning_long = subparsers.add_parser('bin_long',
                                    help='Group the contigs from long reads into bins.')


    # Add the deprecated arguments last so they show up at the bottom of the help text
    train_semi = subparsers.add_parser('train_semi',
                                    help='[deprecated] Train the model using semi-supervised learning.')

    generate_cannot_links = subparsers.add_parser('generate_cannot_links', aliases=['predict_taxonomy',],
                                             help='[deprecated] Run the contig annotation using mmseqs '
                                                  'with GTDB reference genome and generate '
                                                  'cannot-link file used in the semi-supervised deep learning model training. '
                                                  'This will download the GTDB database if not downloaded before.')
    download_GTDB = subparsers.add_parser('download_GTDB',
                help='[deprecated] Download GTDB reference genomes.')

    download_GTDB.add_argument('-f', '--force',
                            required=False,
                            help='Redownload GTDB even if files are found',
                            dest='force',
                            action='store_true',
                            default=None)

    install_skills = subparsers.add_parser('install-skills',
            aliases=['install_skills'],
            help='Install the bundled agent skill(s) so coding agents (e.g. Claude Code) can drive SemiBin2 correctly.')
    install_skills.add_argument('--user', '--global',
            required=False,
            help='Install to the user-wide skills directory ($HOME/.claude/skills) '
                 'instead of the current project (./.claude/skills).',
            dest='install_user',
            action='store_true')
    install_skills.add_argument('--skills-dir',
            required=False,
            help='Explicit destination directory for the skills (overrides both the '
                 'project-local default and --user).',
            dest='skills_dir',
            default=None)

    citation = subparsers.add_parser('citation',
            help='Print citation information')
    cite_format = citation.add_mutually_exclusive_group()
    cite_format.add_argument('--bibtex',
                        action='store_const',
                        dest='cite_format',
                        const='bibtex',
                        help='Print bibTeX formatted citations')
    cite_format.add_argument('--ris',
                        action='store_const',
                        dest='cite_format',
                        const='ris',
                        help='Print RIS formatted citations (can be used with Endnote)')
    cite_format.add_argument('--chicago',
                        action='store_const',
                        dest='cite_format',
                        const='chicago',
                        help='Print Chicago-style citation (default)')

    training_mandatory = train_semi.add_argument_group('Mandatory arguments')
    training_mandatory.add_argument('-i', '--input-fasta',
                   required=True,
                   nargs='*',
                   help='Path to the input fasta file.',
                   dest='contig_fasta',
                   default=None, )
    training_mandatory.add_argument('-c', '--cannot-link',
                         required=True,
                          nargs='*',
                         help='Path to the input cannot link file. '
                         'The file format: `contig_1,contig_2` '
                         '(one row for each cannot link constraint).',
                         dest='cannot_link',
                         default=None)

    training_self_mandatory = training_self.add_argument_group('Mandatory arguments')
    for p in [training_mandatory, training_self_mandatory]:
        p.add_argument('--data',
                             required=True,
                             nargs='*',
                             help='Path to the input data.csv file.',
                             dest='data',
                             default=None,
                             )
        p.add_argument('--data-split',
                             required=True,
                             nargs='*',
                             help='Path to the input data_split.csv file.',
                             dest='data_split',
                             default=None,
                             )
        p.add_argument('-o', '--output',
                              required=True,
                              help='Output directory (will be created if non-existent)',
                              dest='output',
                              default=None,
                              )

    for p in [train_semi, training_self]:
        p.add_argument('--batch-size',
                              required=False,
                              type=int,
                              help='Batch size used in the training process (Default: 2048).',
                              dest='batchsize',
                              default=2048, )

        p.add_argument('--train-from-many',
                           required=False,
                           help='Train the model with several samples.\n'
                                   'You must provide data, data_split, cannot, and fasta files for corresponding samples in the same order. '
                                   'Note: You can only use `--train-from-many` mode when performing single-sample binning. Training from many samples with multi-sample binning is not supported.',
                           dest='train_from_many',
                           action=argparse.BooleanOptionalAction)



    train_semi.add_argument('--epochs', '--epoches', # epoches is kept for backwards compatibilty
                       required=False,
                       type=int,
                       help='Number of epochs used in the training process (Default: 20).',
                       dest='epochs',
                       default=20)


    training_self.add_argument('--epochs', '--epoches', # epoches is kept for backwards compatibilty
                       required=False,
                       type=int,
                       help='Number of epochs used in the training process (Default: 15).',
                       dest='epochs',
                       default=15)



    for p in [single_easy_bin, multi_easy_bin, generate_cannot_links,
                generate_sequence_features_single, generate_sequence_features_multi,
                binning, binning_long]:
        m = p.add_argument_group('Mandatory arguments')

        m.add_argument('-i', '--input-fasta',
                                required=True,
                                help='Path to the input fasta file.',
                                dest='contig_fasta',
                                default=None,)
        m.add_argument('-o', '--output',
                            required=True,
                            help='Output directory (will be created if non-existent)',
                            dest='output',
                            default=None,
                            )
        if p is binning or p is binning_long:
            m.add_argument('--data',
                             required=True,
                             help='Path to the input data.csv file.',
                             dest='data',
                             default=None,)

        if p in [multi_easy_bin, generate_sequence_features_multi]:
            p.add_argument('-b', '--input-bam',
                              required=False,
                              nargs='*',
                              help='Path to the input BAM(.bam)/CRAM(.cram) file(s). '
                                   'If using multiple samples, you can input multiple files.',
                              dest='bams',
                              default=None,
                              )
            p.add_argument('-a', '--abundance', '--abundances',
                           required=False,
                           nargs='*',
                           help='Path to the abundance file from strobealign-aemb. This can only be used when samples used in binning above or equal 5.',
                           dest='abundances',
                           default=None,
                           )
        p.add_argument('--write-pre-reclustering-bins',
                required=False,
                help='Write pre-reclustering bins to disk.',
                dest='write_pre_reclustering_bins',
                action=argparse.BooleanOptionalAction)

        p.add_argument('--tag-output',
                required=False,
                type=str,
                dest='output_tag',
                default='SemiBin',
                help='Tag to add to output file names')

    for p in [single_easy_bin,
                multi_easy_bin,
                generate_cannot_links,
                generate_sequence_features_single,
                generate_sequence_features_multi,
                binning, binning_long,
                concatenate_fasta]:
        p.add_argument('--compression',
                required=False,
                type=str,
                help='Compression type for the output files (accepted values: gz [default]/xz/bz2/none).',
                dest='output_compression',
                default='gz')

    for p in [binning, binning_long]:
        p.add_argument('--model',
                             required=False,
                             type=str,
                             dest='model_path',
                             default=None,
                             help='Path to the trained deep learning model.')


    for p in [single_easy_bin, multi_easy_bin, train_semi, binning, binning_long]:
        p.add_argument('--orf-finder',
                       required=False,
                       type=str,
                       help='ORF finder used to estimate the number of bins (fast-naive/prodigal/fraggenescan)',
                       dest='orf_finder',
                       default='fast-naive')
        p.add_argument('--prodigal-output-faa',
                       required=False,
                       type=str,
                       help='[deprecated] Bypasses ORF calling and uses the provided .faa file instead (must be in same format as prodigal output).',
                       dest='prodigal_output_faa')

    for p in [single_easy_bin, binning, binning_long]:
        p.add_argument('--depth-metabat2',
                       required=False,
                       type=str,
                       help='depth file generated by metabat2 (only used with single-sample binning)',
                       dest='depth_metabat2',
                       default=None,
                       )

    for p in [single_easy_bin, multi_easy_bin, generate_cannot_links, train_semi, binning, generate_sequence_features_single, generate_sequence_features_multi, training_self, binning_long]:
        p.add_argument('--tmpdir',
                       required=False,
                       type=str,
                       help='option to set temporary directory',
                       dest='tmpdir',
                       default=None,
                       )


    for p in [train_semi, generate_cannot_links, binning, single_easy_bin, multi_easy_bin, generate_sequence_features_single, generate_sequence_features_multi, training_self, binning_long]:
        p.add_argument('-p', '--processes', '-t', '--threads',
                   required=False,
                   type=int,
                   help='Number of CPUs used (pass the value 0 to use all CPUs, default: 0)',
                   dest='num_process',
                   default=0,
                   metavar=''
                   )

    for p in [single_easy_bin, binning, binning_long]:
        p.add_argument('--environment', '--habitat', '--biome',
                       required=False,
                       help='Environment for the built-in model (available choices: human_gut/dog_gut/ocean/soil/cat_gut/human_oral/mouse_gut/pig_gut/built_environment/wastewater/chicken_caecum/global).',
                       dest='environment',
                       default=None,
                       )

    for p in [single_easy_bin, multi_easy_bin, generate_cannot_links, generate_sequence_features_single, generate_sequence_features_multi, binning, train_semi, binning_long]:
        p.add_argument('-m', '--min-len',
                       required=False,
                       type=int,
                       help='Minimal length for contigs in binning. '
                            'If you use SemiBin with multi steps and you use this parameter, please use this parameter consistently with all subcommands. '
                            '(Default: SemiBin chooses 1000bp or 2500bp according the ratio of the number of base pairs of contigs between 1000-2500bp).',
                       dest='min_len',
                       default=None,
                       )
        p.add_argument('--ratio',
                       required=False,
                       type=float,
                       help='If the ratio of the number of base pairs of contigs between 1000-2500 bp smaller than this value, the minimal length will be set as 1000bp, otherwise 2500bp. '
                       'Note that setting `--min-length/-m` overrules this parameter. '
                       'If you use SemiBin with multi steps and you use this parameter, please use this parameter consistently with all subcommands. '
                       '(Default: 0.05)',
                       dest='ratio',
                       default=0.05)

    for p in [single_easy_bin, generate_sequence_features_single]:
        p.add_argument('-b', '--input-bam',
                              required=False,
                              nargs='*',
                              help='Path to the input BAM(.bam)/CRAM(.cram) file(s). '
                                   'If using multiple samples, you can input multiple files.'
                                    'If just computing k-mer features, a BAM file is not needed.',
                              dest='bams',
                              default=None,
                              )

        p.add_argument('-a', '--abundance',
                              required=False,
                              nargs='*',
                              help='Path to the abundance file from strobealign-aemb. This can only be used when samples used in binning above or equal 5.',
                              dest='abundances',
                              default=None,
                              )

    for p in [single_easy_bin, multi_easy_bin,
                    generate_sequence_features_single, generate_sequence_features_multi,
                    generate_cannot_links, check_install, concatenate_fasta,
                    train_semi, binning, training_self, binning_long]:
        verbosity = p.add_mutually_exclusive_group()
        # Using verbose1/quiet1 is a hack for the fact that it is hard to make
        # argparse accept options both in the global scope and in the
        # subcommand scope
        verbosity.add_argument('--verbose',
                        required=False,
                        help='Verbose output',
                        dest='verbose1',
                        action='store_true', )
        verbosity.add_argument('--quiet', '-q',
                        required=False,
                        help='Quiet output',
                        dest='quiet1',
                        action='store_true', )
    for p in [single_easy_bin, multi_easy_bin, generate_cannot_links, download_GTDB]:
        p.add_argument('-r', '--reference-db-data-dir', '--reference-db',
                            required=False,
                            help='GTDB reference storage path. (Default: $HOME/.cache/SemiBin/mmseqs2-GTDB).'
                            'If not set --reference-db and SemiBin cannot find GTDB in $HOME/.cache/SemiBin/mmseqs2-GTDB, SemiBin will download GTDB (Note that >100GB of disk space are required).',
                            dest='GTDB_reference',
                            metavar='',
                            default=None)

    for p in [single_easy_bin, generate_cannot_links, multi_easy_bin]:
        p.add_argument('--cannot-name',
                            required=False,
                            help='Name for the cannot-link file (default: cannot).',
                            dest='cannot_name',
                            default='cannot',
                            metavar=''
                            )
        p.add_argument('--taxonomy-annotation-table',
                            required=False,
                            nargs='*',
                            help='Pre-computed mmseqs2 format taxonomy TSV file to bypass mmseqs2 GTDB annotation [advanced]. '
                                 'When running with multi-sample binning, please make sure that the order of the taxonomy TSV file and the contig file (used for the combined fasta) is same.',
                            dest='taxonomy_results_fname',
                            metavar='TAXONOMY_TSV')

    binning_long.add_argument('--minfasta-kbs',
                            required=False,
                            type=int,
                            help='minimum bin size in Kbps (Default: 200).',
                            dest='minfasta_kb',
                            default=200,
                            metavar='')

    for p in [single_easy_bin, multi_easy_bin]:
        p.add_argument('--epochs', '--epoches', # epoches is kept for backwards compatibilty
                       required=False,
                       type=int,
                       help='Number of epochs used in the training process (Default: 15).',
                       dest='epochs',
                       default=15)

        p.add_argument('--batch-size',
                       required=False,
                       type=int,
                       help='Batch size used in the training process (Default: 2048).',
                       dest='batchsize',
                       default=2048)


    for p in [single_easy_bin, multi_easy_bin, binning]:
        p.add_argument('--minfasta-kbs',
                            required=False,
                            type=int,
                            help='minimum bin size in Kbps (Default: 200).',
                            dest='minfasta_kb',
                            default=200,
                            metavar='')

        g = p.add_argument_group('Binning options (advanced use)')
        g.add_argument('--max-edges',
                          required=False,
                          type=int,
                          help='The maximum number of edges that can be connected to one contig (Default: 200).',
                          dest='max_edges',
                          default=200)

        g.add_argument('--max-node',
                          required=False,
                          type=float,
                          dest='max_node',
                          default=1,
                          help='Fraction of contigs that considered to be binned (should be between 0 and 1; default: 1).')

        g.add_argument('--no-recluster',
                           required=False,
                           help='Do not recluster bins.',
                           dest='no_recluster',
                           action='store_true', )



    for p in [multi_easy_bin, generate_sequence_features_multi, concatenate_fasta]:
        p.add_argument('-s', '--separator',
                           required=False,
                           type=str,
                           help='Used when multiple samples binning to separate sample name and contig name (Default is :).',
                           dest='separator',
                           default=':',
                           metavar='')

    for p in [train_semi, binning, single_easy_bin, multi_easy_bin, training_self, binning_long]:
        p.add_argument('--random-seed',
                       required=False,
                       type=int,
                       help='Random seed. Set it to a fixed value to reproduce results across runs. The default is that the seed is set by the system and results may vary between runs.',
                       dest='random_seed',
                       default=None,
                       )

    for p in [generate_cannot_links, generate_sequence_features_single, generate_sequence_features_multi, single_easy_bin, multi_easy_bin]:
        p.add_argument('--ml-threshold',
                       required=False,
                       type=int,
                       help='Length threshold for generating must-link constraints. (By default, the threshold is calculated from the contig, and the default minimum value is 4,000 bp)',
                       dest='ml_threshold',
                       default=None)

    for p in [single_easy_bin, multi_easy_bin, train_semi, binning, training_self, binning_long]:
        p.add_argument('--engine',
                       required=False,
                       type=str,
                       help='device used to train the model (auto/gpu/cpu, auto means if SemiBin detects the gpu, SemiBin will use GPU)',
                       dest='engine',
                       default='auto')

    for p in [single_easy_bin, multi_easy_bin]:
        p.add_argument('--semi-supervised',
                           required=False,
                           help='Train the model with semi-supervised learning.',
                           dest='semi_supervised',
                           action='store_true', )

        p.add_argument('--self-supervised',
                           required=False,
                           help='Train the model with self-supervised learning.',
                           dest='self_supervised',
                           action='store_true', )


        p.add_argument('--sequencing-type',
               required=False,
               type=str,
               help='sequencing type in [short_read/long_read/hybrid], Default: short_read. Note: hybrid is treated as long_read.',
               dest='sequencing_type',
               default='short_read',)


    try:
        import argcomplete
    except ImportError:
        pass
    else:
        argcomplete.autocomplete(parser)
    return parser

def parse_args(args: list[str]) -> argparse.Namespace:
    '''Parse command line arguments

    Prints the help message and exits if ``args`` is empty. Also normalizes
    subcommand aliases (e.g., ``bin_short`` -> ``bin``).
    '''
    parser = semibin_arg_parser()
    if not args:
        parser.print_help(sys.stderr)
        sys.exit()
    args = parser.parse_args(args)
    if hasattr(args, 'no_recluster'):
        args.recluster = not args.no_recluster

    if hasattr(args, 'write_pre_reclustering_bins'):
        if args.write_pre_reclustering_bins is None:
            args.write_pre_reclustering_bins = False

    # Keep the verbose1/quiet1 hack contained in this function
    for hacked in ['verbose', 'quiet']:
        if hasattr(args, f'{hacked}1'):
            if getattr(args, f'{hacked}1'):
                setattr(args, hacked, getattr(args, f'{hacked}1'))
            delattr(args, f'{hacked}1')

    if args.cmd == 'bin_short':
        args.cmd = 'bin'
    if args.cmd == 'install_skills':
        args.cmd = 'install-skills'
    if args.cmd == 'check-install':
        args.cmd = 'check_install'
    return args



def check_install(verbose: bool,
                  orf_finder: str | None = None,
                  allow_missing_mmseqs2: bool = False) -> None:
    '''Executes check_install subcommand, which checks for dependencies

    Exits the program (``sys.exit(1)``) if a required dependency is missing.

    Parameters
    ----------
    verbose : bool
        If true, then prints out all the paths (and GPU information)
    orf_finder : str, optional
        ORF finder that will be used (determines whether prodigal is required)
    allow_missing_mmseqs2 : bool, optional
        If true, then a missing mmseqs2 is not an error (it is only needed for
        semi-supervised training)
    '''
    import torch
    from shutil import which
    dependencies = [
                'bedtools',
                'hmmsearch',
                'FragGeneScan',
                'prodigal',  # prodigal needs to be checked after FragGeneScan
                'mmseqs',
                'samtools',
                ]
    has_fgs = False
    missing_deps = False
    if verbose:
        print("Looking for dependencies...")
    for dep in dependencies:
        dep_path = which(dep)
        if not dep_path:
            if dep == 'mmseqs':
                if not allow_missing_mmseqs2:
                    sys.stderr.write(
                        f"Error: {dep} does not seem to be installed. "
                        "This is only necessary for semi-supervised learning (which is deprecated)\n")
                    missing_deps = True
                elif verbose:
                    print(f'\t{dep} not found. Semi-supervised training (deprecated) will not be possible')
            elif dep == 'samtools':
                if verbose:
                    print(f'\t{dep} not found. CRAM input will not be supported (BAM input is unaffected)')
            elif dep == 'prodigal':
                if not has_fgs:
                    if orf_finder != 'fast-naive':
                        sys.stderr.write(
                                'Error: neither prodigal nor FragGeneScan appear to be available!\n'
                                'You can use --orf-finder=fast-naive to use the builtin simple ORF finder\n')
                        missing_deps = True
                else:
                    if verbose or orf_finder == 'prodigal':
                        sys.stderr.write(
                            'Warning: prodigal does not appear to be available (although FragGeneScan is). '
                            'You must use the `--orf-finder=fast-naive` or `--orf-finder=fraggenescan` options.\n')
                    missing_deps |= (orf_finder == 'prodigal')
            elif dep == 'FragGeneScan':
                pass
            else:
                sys.stderr.write(
                    f"Error: {dep} does not seem to be installed!\n")
                missing_deps = True
        else:
            if dep == 'FragGeneScan':
                has_fgs = True
            if verbose:
                print(f'\t{dep:16}: {dep_path}')
    if verbose:
        if not torch.cuda.is_available():
            print('CUDA is not available, SemiBin will run on CPU')
            print('If you expected a GPU to have been detected, please check your CUDA/Pytorch installation')
            print('For more information: https://semibin.readthedocs.io/en/latest/install/')
        else:
            print('CUDA available, SemiBin can run on GPU')
            print(f'\tCurrent device: {torch.cuda.current_device()}')
            print(f'\tDevice name: {torch.cuda.get_device_name(torch.cuda.current_device())}')
    if missing_deps:
        print('Missing dependencies')
        sys.exit(1)
    else:
        if verbose:
            print('Installation OK')


def predict_taxonomy(logger: logging.Logger,
                     contig_fasta: str,
                     cannot_name: str,
                     taxonomy_results_fname: str | None,
                     GTDB_reference: str | None,
                     num_process: int,
                     binned_length: int,
                     must_link_threshold: int,
                     output: str) -> None:
    """
    Predict taxonomy using mmseqs and generate cannot-link file

    The cannot-link file is written to ``<output>/cannot/<cannot_name>.txt``.

    Parameters
    ----------
    logger : logging.Logger
    contig_fasta : str
        Contig file used
    cannot_name : str
        Name for cannot-link constraint file
    taxonomy_results_fname : str or None
        Pre-computed taxonomy results (``mmseqs createtsv`` format). If None,
        mmseqs is run against GTDB (downloading it if needed)
    GTDB_reference : str or None
        GTDB path (see ``find_or_download_gtdb``)
    num_process : int
        Number of threads for mmseqs
    binned_length : int
        Threshold for contigs used in binning
    must_link_threshold : int
        Threshold of contigs for must-link constraints
    output : str
        Output directory
    """
    import tempfile

    with tempfile.TemporaryDirectory() as tdir:
        filtered_fasta = os.path.join(tdir, 'SemiBinFiltered.fa')
        namelist = []
        num_must_link = 0
        with open(filtered_fasta, 'wt') as out:
            for h,seq in fasta_iter(contig_fasta):
                if len(seq) >= binned_length:
                    out.write(f'>{h}\n{seq}\n')
                    namelist.append(h)
                    if len(seq) >= must_link_threshold:
                        num_must_link += 1
        if taxonomy_results_fname is None:
            from .gtdb import find_or_download_gtdb
            GTDB_reference = find_or_download_gtdb(logger, GTDB_reference, force=False)
            try:
                subprocess.check_call(
                    ['mmseqs',
                     'createdb',
                     filtered_fasta,
                     os.path.join(tdir, 'contig_DB')],
                    stdout=None,
                )
            except Exception as e:
                logger.error(f"Running mmseqs createdb failed: {e}")
                sys.exit(1)
            if os.path.exists(os.path.join(output, 'mmseqs_contig_annotation')):
                shutil.rmtree(os.path.join(output, 'mmseqs_contig_annotation'))
            os.makedirs(os.path.join(output, 'mmseqs_contig_annotation'))
            try:
                subprocess.run(
                    ['mmseqs',
                     'taxonomy',
                     os.path.join(tdir, 'contig_DB'),
                     GTDB_reference,
                     os.path.join(output, 'mmseqs_contig_annotation/mmseqs_contig_annotation'),
                     tdir,
                     '--tax-lineage', '1',
                     '--threads', str(num_process),
                     ],
                    check=True,
                    stdout=None,
                )
            except Exception as e:
                logger.error(f"Running mmseqs taxonomy failed: {e}")
                sys.exit(1)
            taxonomy_results_fname = os.path.join(output,
                                        'mmseqs_contig_annotation',
                                        'taxonomyResult.tsv')
            try:
                subprocess.check_call(
                    ['mmseqs',
                     'createtsv',
                     os.path.join(tdir, 'contig_DB'),
                     os.path.join(output, 'mmseqs_contig_annotation/mmseqs_contig_annotation'),
                     taxonomy_results_fname,
                     ],
                    stdout=None,
                )
            except Exception as e:
                logger.error(f"Running mmseqs createtsv failed: {e}")
                sys.exit(1)

    os.makedirs(os.path.join(output, 'cannot'), exist_ok=True)
    generate_cannot_link(taxonomy_results_fname,
        namelist, num_must_link, os.path.join(output, 'cannot'), cannot_name)

def generate_sequence_features_single(logger: logging.Logger,
                                      contig_fasta: str,
                                      bams: list[str] | None,
                                      binned_length: int,
                                      must_link_threshold: int,
                                      num_process: int,
                                      output: str,
                                      abundances: list[str] | None,
                                      only_kmer: bool = False) -> None:
    """
    Generate data.csv and data_split.csv for training and clustering of single-sample and co-assembly binning mode.

    - ``data.csv`` has the features (k-mer and abundance) for original contigs.
    - ``data_split.csv`` has the features (k-mer and abundance) for contigs
      that are broken up into must-link pairs.

    Parameters
    ----------
    logger : logging.Logger
    contig_fasta : str
        Contig FASTA file
    bams : list of str or None
        BAM files (one per sample)
    binned_length : int
        Minimum contig length
    must_link_threshold : int
        Contigs at least this long are split into must-link pairs
    num_process : int
        Number of processes to use
    output : str
        Output directory
    abundances : list of str or None
        Abundance files (alternative to ``bams``)
    only_kmer : bool, optional
        If True, only k-mer features are computed (and only ``data.csv`` is
        written)
    """
    import pandas as pd

    if bams is None and abundances is None and not only_kmer:
        logger.error(
            "You need to specify input BAM files or abundance files to calculate coverage features.")
        sys.exit(1)

    if (bams is not None or abundances is not None) and only_kmer:
        logger.info('We will only calculate k-mer features.')

    logger.debug('Start generating kmer features from fasta file.')
    kmer_whole = generate_kmer_features_from_fasta(
        contig_fasta, binned_length, 4)
    if only_kmer:
        with atomic_write(os.path.join(output, 'data.csv'), overwrite=True) as ofile:
            kmer_whole.to_csv(ofile)
        return

    kmer_split = generate_kmer_features_from_fasta(
        contig_fasta, 1000, 4, split=True, split_threshold=must_link_threshold)

    if bams:
        is_combined = len(bams) >= 5
        logger.info('Calculating coverage for every sample.')

        with Pool(min(num_process, len(bams))) as pool:
            results = [
                pool.apply_async(
                    generate_cov,
                    args=(
                        bam_file,
                        bam_index,
                        output,
                        must_link_threshold,
                        is_combined,
                        binned_length,
                        logger,
                        None
                    ))
                for bam_index, bam_file in enumerate(bams)]
            for r in results:
                s = r.get()
                logger.info(f'Processed: {s}')

        for bam_index, bam_file in enumerate(bams):
            if not os.path.exists(
                    os.path.join(output,
                                 f'{os.path.split(bam_file)[-1]}_{bam_index}_data_cov.csv')):
                logger.error(
                    f"Generating coverage file failed (for BAM file {bam_file})")
                sys.exit(1)
            if is_combined:
                if not os.path.exists(
                    os.path.join(output,
                                 f'{os.path.split(bam_file)[-1]}_{bam_index}_data_split_cov.csv')):
                    logger.error(
                        f"Generating split coverage file failed (for BAM file {bam_file})")
                    sys.exit(1)

        data_cov, data_split_cov = combine_cov(output, bams, is_combined)

    if abundances:
        if len(abundances) < 5:
            logger.error(
                "Abundances from strobealign-aemb can only be used with at least 5 samples.")
            sys.exit(1)
        logger.info('Reading abundance information from abundance files.')
        data_cov, data_split_cov = generate_cov_from_abundances(abundances, output, contig_fasta, binned_length)
        is_combined = True

    if is_combined:
        data_split = pd.merge(kmer_split, data_split_cov, how='inner', on=None,
                                  left_index=True, right_index=True, sort=False)
    else:
        data_split = kmer_split

    kmer_whole.index = kmer_whole.index.astype(str)
    data = pd.merge(kmer_whole, data_cov, how='inner', on=None,
                                  left_index=True, right_index=True, sort=False)

    with atomic_write(os.path.join(output, 'data.csv'), overwrite=True) as ofile:
        data.to_csv(ofile)

    with atomic_write(os.path.join(output, 'data_split.csv'), overwrite=True) as ofile:
        data_split.to_csv(ofile)


def generate_sequence_features_multi(logger: logging.Logger, args: argparse.Namespace) -> list[str]:
    """
    Generate data.csv and data_split.csv for every sample of multi-sample binning mode.

    - ``data.csv`` has the features (k-mer and abundance) for original contigs.
    - ``data_split.csv`` has the features (k-mer and abundance) for contigs
      that are broken up into must-link pairs.

    The concatenated input FASTA (see ``concatenate_fasta``) is split into
    one FASTA file per sample (``<output>/samples/<sample>.fa``) and the
    features are written to ``<output>/samples/<sample>/``.

    Returns
    -------
    sample_list : list of str
        Sample names (in input order)
    """
    import pandas as pd

    if not args.bams and not args.abundances:
        logger.error(
            "You need to specify input BAM files or abundance files.")
        sys.exit(1)

    n_sample = len(args.bams) if args.bams else len(args.abundances)
    if args.abundances and n_sample < 5:
        logger.error(
            "Abundances from strobealign-aemb can only be used when at least 5 samples are used.")
        sys.exit(1)

    is_combined = n_sample >= 5

    # Generate contig file for every sample
    sample_list = []
    contig_lengths = []
    sample_longest = {}

    os.makedirs(os.path.join(args.output, 'samples'), exist_ok=True)

    def fasta_sample_iter(fn: str):
        '''Yields (sample_name, contig_name, seq) tuples'''
        for h,seq in fasta_iter(fn):
            if args.separator not in h:
                raise ValueError(
                    f"Expected contigs to contain separator character ({args.separator}), found {h}")
            sample_name, contig_name = h.split(args.separator, 1)
            yield sample_name, contig_name, seq

    for sample_name, contigs in groupby(fasta_sample_iter(args.contig_fasta), lambda sample_contig_seq : sample_contig_seq[0]):
        with utils.possibly_compressed_write(os.path.join(args.output, 'samples', f'{sample_name}.fa')) as out:
            longest = 0
            for _, contig_name, seq in contigs:
                out.write(f'>{contig_name}\n{seq}\n')
                contig_lengths.append(len(seq))
                longest = max(longest, len(seq))
        sample_longest[sample_name] = longest
        sample_list.append(sample_name)
    if not contig_lengths:
        logger.error(f'Input file {args.contig_fasta} is empty. Please check inputs.')
        sys.exit(1)
    if len(sample_list) != len(set(sample_list)):
        logger.error(f'Concatenated FASTA file {args.contig_fasta} not in expected format. Samples should follow each other.')
        sys.exit(1)

    must_link_threshold = get_must_link_threshold(contig_lengths) if args.ml_threshold is None else args.ml_threshold
    no_must_link = [sn for sn in sample_list if sample_longest[sn] < must_link_threshold]
    if no_must_link:
        shown = ', '.join(no_must_link[:10])
        if len(no_must_link) > 10:
            shown += f', ... ({len(no_must_link) - 10} more)'
        logger.error(
            f'{len(no_must_link)} of {len(sample_list)} samples have no contigs with at least {must_link_threshold} basepairs '
            f'(the must-link threshold), so no must-link pairs can be generated for them: {shown}. '
            'Remove these samples from the concatenated FASTA file or lower --ml-threshold.')
        sys.exit(1)
    binning_threshold = {}
    for sample in sample_list:
        binning_threshold[sample] = utils.maybe_compute_min_length(
                                        args.min_len,
                                        os.path.join(args.output, f'samples/{sample}.fa'),
                                        args.ratio)

    if args.bams:
        logger.info('Calculating coverage for every sample.')
        with Pool(min(args.num_process, len(args.bams))) as pool:
            results = [
                pool.apply_async(
                            generate_cov,
                             args=(
                                 bam_file,
                                 bam_index,
                                 os.path.join(args.output, 'samples'),
                                 must_link_threshold,
                                 is_combined,
                                 binning_threshold,
                                 logger,
                                 args.separator,
                             ))
                for bam_index, bam_file in enumerate(args.bams)]
            for r in results:
                s = r.get()
                logger.info(f'Processed: {s}')

        for bam_index, bam_file in enumerate(args.bams):
            if not path.exists(path.join(args.output, 'samples',
                            f'{path.split(bam_file)[-1]}_{bam_index}_data_cov.csv')):
                logger.error(
                    f"Generating coverage file failed (for BAM file {bam_file})")
                sys.exit(1)
            if is_combined:
                if not path.exists(path.join(args.output, 'samples',
                            f'{path.split(bam_file)[-1]}_{bam_index}_data_split_cov.csv')):
                    logger.error(
                        f"Generating split coverage file failed (for BAM file {bam_file})")
                    sys.exit(1)

        # Generate cov features for every sample
        data_cov, data_split_cov = combine_cov(os.path.join(args.output, 'samples'), args.bams, is_combined)
        if is_combined:
            data_split_cov = data_split_cov.reset_index()
            columns_list = list(data_split_cov.columns)
            columns_list[0] = 'contig_name'
            data_split_cov.columns = columns_list

        data_cov = data_cov.reset_index()
        columns_list = list(data_cov.columns)
        columns_list[0] = 'contig_name'
        data_cov.columns = columns_list

        for sample in sample_list:
            output_path = os.path.join(args.output, 'samples', sample)
            os.makedirs(output_path, exist_ok=True)

            part_data = split_data(data_cov, sample, args.separator, is_combined)
            part_data.to_csv(os.path.join(output_path, 'data_cov.csv'))

            if is_combined:
                part_data = split_data(data_split_cov, sample, args.separator, is_combined)
                part_data.to_csv(os.path.join(
                    output_path, 'data_split_cov.csv'))

            sample_contig_fasta = os.path.join(
                args.output, f'samples/{sample}.fa')
            kmer_whole = generate_kmer_features_from_fasta(
                sample_contig_fasta, binning_threshold[sample], 4)
            kmer_split = generate_kmer_features_from_fasta(
                sample_contig_fasta, 1000, 4, split=True, split_threshold=must_link_threshold)

            sample_cov = pd.read_csv(os.path.join(output_path, 'data_cov.csv'), index_col=0)
            kmer_whole.index = kmer_whole.index.astype(str)
            sample_cov.index = sample_cov.index.astype(str)
            data = pd.merge(kmer_whole, sample_cov, how='inner', on=None,
                            left_index=True, right_index=True, sort=False)
            if is_combined:
                sample_cov_split = pd.read_csv(os.path.join(
                    output_path, 'data_split_cov.csv'), index_col=0)
                data_split = pd.merge(kmer_split, sample_cov_split, how='inner', on=None,
                                      left_index=True, right_index=True, sort=False)
            else:
                data_split = kmer_split

            with atomic_write(os.path.join(output_path, 'data.csv'), overwrite=True) as ofile:
                data.to_csv(ofile)

            with atomic_write(os.path.join(output_path, 'data_split.csv'), overwrite=True) as ofile:
                data_split.to_csv(ofile)

    if args.abundances:
        logger.info('Reading abundance information from abundance files.')
        abun_split = generate_cov_from_abundances(args.abundances,
                                                  os.path.join(args.output, 'samples'),
                                                  contig_path=args.contig_fasta,
                                                  sep=args.separator,
                                                  sample_contig_threshold=binning_threshold)
        abun_split = abun_split.reset_index()
        columns_list = list(abun_split.columns)
        columns_list[0] = 'contig_name'
        abun_split.columns = columns_list

        for sample in sample_list:
            output_path = os.path.join(args.output, 'samples', sample)
            os.makedirs(output_path, exist_ok=True)
            part_data_split = split_data(abun_split, sample, args.separator, is_combined=True)
            part_data_split.to_csv(os.path.join(
                output_path, 'data_split_cov.csv'))

            index_name = part_data_split.index.tolist()
            data_index_name = []
            for t in range(len(index_name) // 2):
                data_index_name.append(index_name[2 * t][0:-2])
            part_data_split_values = part_data_split.values

            part_data = (part_data_split_values[::2] + part_data_split_values[1::2]) / 2
            columns = [f'{abun}' for abun in args.abundances]
            part_data = pd.DataFrame(part_data, index=data_index_name, columns=columns)
            part_data.to_csv(os.path.join(
                output_path, 'data_cov.csv'))

            sample_contig_fasta = os.path.join(
                args.output, f'samples/{sample}.fa')
            kmer_whole = generate_kmer_features_from_fasta(
                sample_contig_fasta, binning_threshold[sample], 4)
            kmer_split = generate_kmer_features_from_fasta(
                sample_contig_fasta, 1000, 4, split=True, split_threshold=must_link_threshold)
            data = pd.merge(kmer_whole, part_data, how='inner', on=None,
                            left_index=True, right_index=True, sort=False)
            data_split = pd.merge(kmer_split, part_data_split, how='inner', on=None,
                                  left_index=True, right_index=True, sort=False)

            with atomic_write(os.path.join(output_path, 'data.csv'), overwrite=True) as ofile:
                data.to_csv(ofile)

            with atomic_write(os.path.join(output_path, 'data_split.csv'), overwrite=True) as ofile:
                data_split.to_csv(ofile)

    return sample_list


def training(logger: logging.Logger,
             contig_fasta: list[str] | None,
             data: list[str],
             data_split: list[str],
             cannot_link: list[str] | None,
             *,
             output: str,
             device,
             mode: str,
             args: argparse.Namespace) -> None:
    """
    Train the model and save it to ``<output>/model.pt``

    Uses semi-supervised or self-supervised training depending on
    ``args.training_type``.

    Parameters
    ----------
    logger : logging.Logger
    contig_fasta : list of str or None
        Contig FASTA files (only needed for semi-supervised training)
    data : list of str
        ``data.csv`` files (one per sample)
    data_split : list of str
        ``data_split.csv`` files (one per sample)
    cannot_link : list of str or None
        Cannot-link files (only needed for semi-supervised training)
    output : str
        Output directory
    device : torch.device
    mode : str
        'single' (train from a single sample) or 'several' (train from
        multiple samples)
    args : argparse.Namespace
        Command line arguments (for training options)
    """
    from .semi_supervised_model import train_semi
    from .self_supervised_model import train_self
    import pandas as pd

    if mode == 'single':
        logger.info('Start training from a single sample.')
        features = pd.read_csv(data[0], index_col=0)
        # If there are coverage variance columns (which are named `*_var`),
        # coverage is not part of the model input
        col_name = features.columns[-1].split('_')[-1]
        is_combined = col_name != 'var'

    else:
        logger.info('Start training from multiple samples.')
        is_combined = False

    if args.training_type == 'semi':
        binned_lengths = []
        for fafile in contig_fasta:
            binned_lengths.append(
                    utils.maybe_compute_min_length(args.min_len, fafile, args.ratio))
            if mode == 'single':
                break

        model = train_semi(
            logger,
            output,
            contig_fasta,
            binned_lengths,
            data,
            data_split,
            cannot_link,
            is_combined=is_combined,
            batchsize=args.batchsize,
            epochs=args.epochs,
            device=device,
            num_process=args.num_process,
            mode=mode,
            prodigal_output_faa=args.prodigal_output_faa,
            orf_finder=args.orf_finder)
    else:
        model = train_self(logger,
                           data,
                           data_split,
                           is_combined,
                           args.batchsize,
                           args.epochs,
                           device,
                           args.num_process,
                           mode)
    model.save_with_params_to(os.path.join(output, 'model.pt'))


def binning_preprocess(data: str,
                       depth_metabat2: str | None,
                       model_path: str | None,
                       environment: str | None,
                       device):
    '''Load features and model for binning

    Parameters
    ----------
    data : str
        ``data.csv`` features file
    depth_metabat2 : str or None
        Depth file from MetaBAT2 (``jgi_summarize_bam_contig_depths``) to use
        instead of the coverage in ``data``
    model_path : str or None
        Trained model (ignored if ``environment`` is given)
    environment : str or None
        Use the pretrained model for this environment
    device : torch.device

    Returns
    -------
    is_combined : bool
        Whether coverage is part of the model input
    n_sample : int
        Number of samples
    data : pd.DataFrame
        Contig features
    model : torch.nn.Module
        The loaded model
    '''
    import pandas as pd
    from .semi_supervised_model import model_load
    logger = logging.getLogger('SemiBin2')
    data = pd.read_csv(data, index_col=0)
    data.index = data.index.astype(str)

    if depth_metabat2 is None:
        col_name = data.columns[-1].split('_')[-1]
        is_combined = col_name != 'var'
        n_sample = (data.shape[1] - 136) // 2 if not is_combined else (data.shape[1] - 136)
    else:
        is_combined = False
        n_sample = 1
        depth_metabat2 = pd.read_csv(depth_metabat2, sep='\t')
        depth_metabat2.set_index(['contigName'], inplace=True)
        depth_metabat2.drop(['contigLen', 'totalAvgDepth'], axis=1, inplace=True)
        depth_metabat2.index.name = None
        data = pd.merge(data, depth_metabat2, how='inner', on=None,
                 left_index=True, right_index=True, sort=False)
        if data.shape[1] != 138:
            logger.error(
                "Depth file from Metabat2 can only be used for single-sample binning!")
            sys.exit(1)

    model_path = model_path if environment is None else get_model_path(environment)
    if environment is not None:
        if data.shape[1] != 138:
            logger.error("The provided pretrained model can only be used for single-sample binning!")
            sys.exit(1)

    model = model_load(model_path, device)

    return is_combined, n_sample, data, model

def binning_long(logger: logging.Logger,
                 data: str,
                 minfasta: int,
                 binned_length: int,
                 contig_dict: dict[str, str],
                 model_path: str | None,
                 output: str,
                 device,
                 environment: str | None, *,
                 args: argparse.Namespace) -> str:
    """
    Cluster the contigs to get the final bins (long-read mode)

    See ``binning_short`` for the meaning of the arguments and return value.
    """
    from .long_read_cluster import cluster_long_read
    logger.info('Start binning.')
    is_combined, n_sample, data, model = binning_preprocess(data, getattr(args, 'depth_metabat2', None), model_path, environment, device)
    return cluster_long_read(logger,
                      model,
                      data,
                      device,
                      is_combined,
                      n_sample,
                      output,
                      contig_dict,
                      binned_length=binned_length,
                      minfasta=minfasta,
                      args=args,
                      )

def binning_short(logger: logging.Logger,
                  data: str,
                  minfasta: int,
                  binned_length: int,
                  contig_dict: dict[str, str],
                  model_path: str | None,
                  output: str,
                  device,
                  environment: str | None, *,
                  args: argparse.Namespace) -> str:
    """
    Cluster the contigs to get the final bins (short-read mode)

    Parameters
    ----------
    logger : logging.Logger
    data : str
        ``data.csv`` features file
    minfasta : int
        Minimum bin size (in basepairs) for a bin to be output
    binned_length : int
        Minimum contig length
    contig_dict : dict[str, str]
        contig name -> sequence
    model_path : str or None
        Path to the trained model (ignored if ``environment`` is given)
    output : str
        Output directory
    device : torch.device
    environment : str or None
        Use the pretrained model for this environment
    args : argparse.Namespace
        Command line arguments (for clustering and output options)

    Returns
    -------
    bin_dir : str
        Directory containing the final bins
    """
    from .cluster import cluster
    logger.info('Start binning.')

    is_combined, n_sample, data, model = binning_preprocess(data, getattr(args, 'depth_metabat2', None), model_path, environment, device)
    return cluster(
        logger,
        model=model,
        data=data,
        device=device,
        is_combined=is_combined,
        n_sample=n_sample,
        out=output,
        contig_dict=contig_dict,
        args=args,
        binned_length=binned_length,
        minfasta=minfasta)


def single_easy_binning(logger: logging.Logger,
                        args: argparse.Namespace,
                        binned_length: int,
                        must_link_threshold: int,
                        contig_dict: dict[str, str],
                        device) -> None:
    """
    Run the whole pipeline for single-sample and co-assembly binning

    Combines `generate_cannot_links` (if semi-supervised),
    `generate_sequence_features_single`, `train` (unless a pretrained model is
    used), and `bin` in one command.
    """
    if args.environment is None:
        logger.info('Generating training data...')
    else:
        logger.info('Generating features for pretrained model...')
    if args.depth_metabat2 is None and args.bams is None and args.abundances is None:
        logger.error(
            "You need to input BAM files if you want to calculate coverage features.")
        sys.exit(1)

    if (args.bams is not None or args.abundances is not None) and args.depth_metabat2 is not None:
        logger.info('We will use abundance information from Metabat2.')

    if args.depth_metabat2 and args.environment is None:
        logger.error(
            "You need to use one of our provided models if you provide a depth file from Metabat2.")
        sys.exit(1)

    generate_sequence_features_single(
        logger,
        args.contig_fasta,
        args.bams,
        binned_length,
        must_link_threshold,
        args.num_process,
        args.output,
        args.abundances,
        only_kmer=args.depth_metabat2)

    data_path = os.path.join(args.output, 'data.csv')
    if not args.depth_metabat2:
        data_split_path = os.path.join(args.output, 'data_split.csv')

    if args.environment is None:
        if args.training_type == 'semi':
            logger.info('Running mmseqs and generate cannot-link file.')
            predict_taxonomy(
                logger,
                args.contig_fasta,
                args.cannot_name,
                None if args.taxonomy_results_fname is None else args.taxonomy_results_fname[0],
                args.GTDB_reference,
                args.num_process,
                binned_length,
                must_link_threshold,
                args.output)
            logger.info('Training model and clustering.')
            fasta = [args.contig_fasta]
            cannot_link = [os.path.join(args.output, 'cannot', f'{args.cannot_name}.txt')]


        else:
            fasta = None
            cannot_link = None
        training(logger, fasta,
                 [data_path], [data_split_path],
                 cannot_link=cannot_link,
                 output=args.output,
                 device=device,
                 mode='single',
                 args=args)

    binning_kwargs = {
        'logger': logger,
        'data': data_path,
        'args': args,
        'minfasta': args.minfasta_kb * 1000,
        'binned_length': binned_length,
        'contig_dict': contig_dict,
        'model_path':
                os.path.join(args.output, 'model.pt') \
                        if args.environment is None \
                        else None,
        'output': args.output,
        'device': device,
        'environment': args.environment,
    }

    if args.sequencing_type == 'short_read':
        binning_short(**binning_kwargs)
    else:
        binning_long(**binning_kwargs)


def multi_easy_binning(logger: logging.Logger, args: argparse.Namespace, device) -> None:
    """
    Run the whole pipeline for multi-sample binning

    Combines `generate_cannot_links` (if semi-supervised),
    `generate_sequence_features_multi`, `train`, and `bin` (for each sample)
    in one command. The bins of all samples are then copied to
    ``<output>/bins``.
    """
    logger.info('Performing multi-sample binning')
    logger.info('Generating training data...')

    sample_list = generate_sequence_features_multi(logger, args)

    sample_bin_dirs = {}
    for sample_index, sample in enumerate(sample_list):
        sample_fasta = os.path.join(
            args.output, 'samples', f'{sample}.fa')
        sample_data = os.path.join(args.output, 'samples', sample, 'data.csv')
        sample_data_split = os.path.join(
            args.output, 'samples', sample, 'data_split.csv')

        c_min_len, must_link_threshold, contig_dict = load_fasta(sample_fasta, args.ratio)

        binned_length = c_min_len if args.min_len is None else args.min_len
        logger.info(f'Training model and clustering for sample "{sample}"')
        if args.training_type == 'semi':
            logger.debug(f'Running taxonomic prediction (semi-supervised mode) for {sample}')
            predict_taxonomy(
                logger,
                sample_fasta,
                sample,
                None if args.taxonomy_results_fname is None else args.taxonomy_results_fname[sample_index],
                args.GTDB_reference,
                args.num_process,
                binned_length,
                must_link_threshold if args.ml_threshold is None else args.ml_threshold,
                os.path.join(args.output, 'samples', sample))

            sample_fasta = [sample_fasta]
            sample_cannot = [os.path.join(
                args.output, 'samples', sample, 'cannot', f'{sample}.txt')]
        else:
            sample_fasta = None
            sample_cannot = None
        training(logger, sample_fasta,
                 [sample_data], [sample_data_split], sample_cannot,
                 output=os.path.join(args.output, 'samples', sample),
                 device=device,
                 mode='single',
                 args=args)

        binning_kwargs = {
            'logger': logger,
            'args': args,
            'data': sample_data,
            'minfasta': args.minfasta_kb * 1000,
            'binned_length': binned_length,
            'contig_dict': contig_dict,
            'model_path': os.path.join(args.output, 'samples', sample, 'model.pt'),
            'output': os.path.join(args.output, 'samples', sample),
            'device': device,
            'environment': None,
        }

        if args.sequencing_type == 'short_read':
            sample_bin_dirs[sample] = binning_short(**binning_kwargs)
        else:
            sample_bin_dirs[sample] = binning_long(**binning_kwargs)

    collect_sample_bins(logger, os.path.join(args.output, 'bins'),
                        [(sample, sample_bin_dirs[sample]) for sample in sample_list])


def collect_sample_bins(logger: logging.Logger,
                        bins_dir: str,
                        sample_bin_dirs: list[tuple[str, str]]) -> None:
    """
    Copy the bins of each sample into ``bins_dir`` as ``<sample>_<bin file>``

    ``bins_dir`` is cleared first (with a warning) if it already exists, so
    that bins left over from a previous run are not mixed in.

    Parameters
    ----------
    logger : logging.Logger
    bins_dir : str
        Destination directory
    sample_bin_dirs : list of (str, str)
        Pairs of (sample name, directory with that sample's bins)
    """
    if os.path.exists(bins_dir):
        logger.warning(f'Previous output directory `{bins_dir}` found. Over-writing it.')
        shutil.rmtree(bins_dir)
    os.makedirs(bins_dir)
    for sample, bin_dir in sample_bin_dirs:
        for bin_fname in os.listdir(bin_dir):
            shutil.copyfile(os.path.join(bin_dir, bin_fname),
                            os.path.join(bins_dir, f'{sample}_{bin_fname}'))


def split_contigs(logger: logging.Logger, contig_fasta: str, *, output: str, min_length: int) -> str:
    '''Split each contig into two halves (``<contig>_1`` and ``<contig>_2``)

    Contigs shorter than ``min_length`` are dropped. This is used to generate
    abundance features for must-link pairs with external tools.

    Returns
    -------
    oname : str
        Output file (``<output>/split_contigs.fna.gz``)
    '''
    from .utils import possibly_compressed_write
    os.makedirs(output, exist_ok=True)

    oname = f"{output}/split_contigs.fna.gz"
    with possibly_compressed_write(oname) as ofile:
        for h, seq in fasta_iter(contig_fasta):
            if len(seq) < min_length:
                continue
            half = len(seq) // 2
            h1 = h + "_1"
            seq1 = seq[:half]
            h2 = h + "_2"
            seq2 = seq[half:]
            ofile.write(f">{h1}\n{seq1}\n")
            ofile.write(f">{h2}\n{seq2}\n")
    return oname


def install_skills(logger: logging.Logger, *, to_user: bool, skills_dir: str | None = None) -> None:
    '''Install the agent skill(s) bundled with SemiBin.

    Parameters
    ----------
    to_user : bool
        If True, install to $HOME/.claude/skills; otherwise install to
        ./.claude/skills in the current working directory.
    skills_dir : str, optional
        Explicit destination directory, overriding both defaults above.
    '''
    src_root = os.path.join(os.path.dirname(__file__), 'skills')
    if not os.path.isdir(src_root):
        logger.error(f'Bundled skills directory not found at `{src_root}`. This is likely a packaging problem.')
        sys.exit(1)

    if skills_dir is not None:
        dest_root = skills_dir
    elif to_user:
        dest_root = os.path.join(os.path.expanduser('~'), '.claude', 'skills')
    else:
        dest_root = os.path.join(os.getcwd(), '.claude', 'skills')

    skills = sorted(d for d in os.listdir(src_root)
                        if os.path.isdir(os.path.join(src_root, d)))
    if not skills:
        logger.error(f'No skills found to install in `{src_root}`.')
        sys.exit(1)

    os.makedirs(dest_root, exist_ok=True)
    for skill in skills:
        src = os.path.join(src_root, skill)
        dest = os.path.join(dest_root, skill)
        if os.path.exists(dest):
            logger.warning(f'Existing skill at `{dest}` found. Over-writing it.')
            shutil.rmtree(dest)
        shutil.copytree(src, dest)
        logger.info(f'Installed skill `{skill}` to `{dest}`.')
    logger.info(f'Installed {len(skills)} skill(s) to `{dest_root}`.')


def log_subprocess(event: str, *args, **kwargs) -> None:
    '''Audit hook (see ``sys.addaudithook``) that logs subprocess command lines'''
    if event == 'subprocess.Popen':
        (executable, args, _cwd, _env) = args[0]
        logger = logging.getLogger('SemiBin2')
        logger.debug(f'Running command: {executable} (full command line: `{" ".join(args)}`)')


def main2(raw_args: list[str] | None = None, is_semibin2: bool = True) -> int | None:
    '''Entry point for the ``SemiBin2`` command

    Parameters
    ----------
    raw_args : list of str, optional
        Command line arguments (defaults to ``sys.argv[1:]``)
    is_semibin2 : bool, optional
        Must be True (SemiBin1 is no longer supported)
    '''
    if not is_semibin2:
        raise NotImplementedError(f'SemiBin 1 is no longer supported in SemiBin v{__version__}.')
    import tempfile

    if raw_args is None:
        raw_args = sys.argv[1:]
    args = parse_args(raw_args)

    logger = logging.getLogger('SemiBin2')

    # We will always log to the log file with DEBUG level and set the console
    # log level based on the arguments
    logger.setLevel(logging.DEBUG)
    if args.verbose:
        loglevel = logging.DEBUG
    elif args.quiet:
        loglevel = logging.ERROR
    else:
        loglevel = logging.INFO
    if lvl := os.environ.get('SEMIBIN_DEBUG'):
        try:
            lvl = int(lvl)
        except ValueError:
            raise ValueError('SEMIBIN_DEBUG environment variable must be an integer')
        if lvl > 0:
            loglevel = logging.DEBUG
    try:
        import coloredlogs
        coloredlogs.install(level=loglevel, logger=logger)
    except ImportError:
        sh = logging.StreamHandler()
        sh.setFormatter(logging.Formatter('[%(asctime)s] %(levelname)s: %(message)s'))
        sh.setLevel(loglevel)
        logger.addHandler(sh)

    sys.addaudithook(log_subprocess)

    if args.cmd == 'update_model':
        import torch
        from .semi_supervised_model import model_load
        model = model_load(args.model_path, torch.device('cpu'), warn_on_old_format=False)
        model.save_with_params_to(args.output)
        return 0

    if args.cmd == 'install-skills':
        install_skills(logger, to_user=args.install_user, skills_dir=args.skills_dir)
        return 0


    if args.cmd not in ['citation', 'download_GTDB', 'check_install']:
        os.makedirs(args.output, exist_ok=True)
        fh = logging.FileHandler(os.path.join(args.output, "SemiBinRun.log"))
        fh.setFormatter(logging.Formatter('[%(asctime)s] %(levelname)s: %(message)s'))
        logger.addHandler(fh)
    logger.info(f'Running SemiBin2 version {__version__}')
    logger.debug(f'Starting SemiBin2 with arguments: {raw_args}')
    logger.debug(f'Parsed arguments as: {args}')

    if args.verbose and args.quiet:
        logger.warning('Both verbose and quiet are set, output will be verbose')

    validate_normalize_args(logger, args)

    if getattr(args, 'training_type', None) == 'semi':
        logger.info('Currently using semi-supervised mode. This is generally only useful for backwards compability.')


    if args.cmd == 'citation':
        from . import citation
        if args.cite_format == 'bibtex':
            print(citation.BIBTEX)
        elif args.cite_format == 'ris':
            print(citation.RIS)
        elif args.cite_format == 'chicago':
            print(citation.CHICAGO)
        else:
            print(citation.CHICAGO)
            print(f'\nUse `SemiBin2 citation --help` to see all available citation formats')
        sys.exit(0)
    if args.cmd in ['single_easy_bin', 'multi_easy_bin', 'train_semi', 'bin', 'train_self', 'bin_long']:
        import torch
        if args.engine == 'cpu':
            device = torch.device("cpu")
            logger.info('Running with CPU.')

        else:
            if torch.cuda.is_available():
                device = torch.device("cuda")
                logger.info('Running with GPU.')
            else:
                device = torch.device("cpu")
                logger.warning('Did not detect GPU or CUDA was not installed/supported, using CPU.')

    if getattr(args, 'tmpdir', None) is not None:
        os.environ['TMPDIR'] = args.tmpdir
        os.makedirs(args.tmpdir, exist_ok=True)

    if getattr(args, 'random_seed', None) is not None:
        set_random_seed(args.random_seed)

    with tempfile.TemporaryDirectory() as tdir:
        if hasattr(args, 'bams') and args.bams is not None:
            args.bams = maybe_crams2bams(args.bams, args.contig_fasta, args.num_process, tdir)

        if args.cmd in ['generate_cannot_links', 'generate_sequence_features_single', 'bin','single_easy_bin', 'bin_long']:
            c_min_len, must_link_threshold, contig_dict = load_fasta(args.contig_fasta, args.ratio)
            if args.min_len is None:
                binned_length = c_min_len
            else:
                binned_length = args.min_len
            if not contig_dict:
                logger.error(f'Input file {args.contig_fasta} is empty. Please check inputs.')
                sys.exit(1)
            n_pass = sum(len(c) >= binned_length for c in contig_dict.values())
            if n_pass == 0:
                logger.error(f'Input file {args.contig_fasta} contains {len(contig_dict)} contigs, but all are shorter than {binned_length} basepairs.')
                sys.exit(1)
            elif n_pass < 4:
                logger.error(f'There are {len(contig_dict)} contigs in input file {args.contig_fasta}, but only {n_pass} contain(s) at least {binned_length} basepairs.')
                sys.exit(1)

        if args.cmd in ['generate_cannot_links', 'generate_sequence_features_single', 'generate_sequence_features_multi', 'single_easy_bin', 'multi_easy_bin']:
            if args.ml_threshold is not None:
                must_link_threshold = args.ml_threshold

        if args.cmd in ['generate_sequence_features_single', 'single_easy_bin']:
            longest = max(len(c) for c in contig_dict.values())
            if longest < must_link_threshold:
                logger.error(f'There are {len(contig_dict)} contigs in input file {args.contig_fasta}, but none contain at least {must_link_threshold} basepairs (the longest is {longest}), so no must-link pairs can be generated.')
                sys.exit(1)

        if args.cmd == 'check_install':
            check_install(True, allow_missing_mmseqs2=args.allow_missing_mmseqs2)
        elif args.cmd == 'download_GTDB':
            from .gtdb import find_or_download_gtdb
            find_or_download_gtdb(logger, args.GTDB_reference, args.force)

        elif args.cmd == 'generate_cannot_links':
            predict_taxonomy(
                logger,
                args.contig_fasta,
                args.cannot_name,
                taxonomy_results_fname=None if args.taxonomy_results_fname is None else args.taxonomy_results_fname[0],
                GTDB_reference=args.GTDB_reference,
                num_process=args.num_process,
                binned_length=binned_length,
                must_link_threshold=must_link_threshold,
                output=args.output)

        elif args.cmd == 'generate_sequence_features_single':
            generate_sequence_features_single(
                logger,
                args.contig_fasta,
                args.bams,
                binned_length,
                must_link_threshold,
                args.num_process,
                args.output,
                args.abundances,
                args.kmer)

        elif args.cmd == 'generate_sequence_features_multi':
            generate_sequence_features_multi(logger, args)

        elif args.cmd == 'train_semi':
            training(logger,
                    contig_fasta=args.contig_fasta,
                    data=args.data,
                    data_split=args.data_split,
                    cannot_link=args.cannot_link,
                    output=args.output,
                    device=device,
                    mode=args.mode,
                    args=args)

        elif args.cmd == 'train_self':
            training(logger,
                    contig_fasta=None,
                    data=args.data,
                    data_split=args.data_split,
                    cannot_link=None,
                    output=args.output,
                    device=device,
                    mode=args.mode,
                    args=args)


        elif args.cmd == 'bin':
            binning_short(logger, args.data, args.minfasta_kb * 1000, binned_length,
                    environment=args.environment, contig_dict=contig_dict,
                    model_path=args.model_path, output=args.output,
                    device=device, args=args)

        elif args.cmd == 'bin_long':
            binning_long(logger, args.data, args.minfasta_kb * 1000,
                    binned_length, environment=args.environment,
                    contig_dict=contig_dict, model_path=args.model_path,
                    output=args.output, device=device, args=args)

        elif args.cmd == 'single_easy_bin':
            check_install(False, args.orf_finder, allow_missing_mmseqs2=(args.environment is not None or args.training_type == 'self'))
            if args.environment is not None:
                if args.depth_metabat2 is None:
                    n_sample = len(args.bams) if args.bams else len(args.abundances)
                    if n_sample != 1:
                        logger.error(
                            "The provided pretrained model can only be used for single-sample binning!")
                        sys.exit(1)

            single_easy_binning(
                logger,
                args,
                binned_length,
                must_link_threshold,
                contig_dict,
                device)

        elif args.cmd == 'multi_easy_bin':
            check_install(False, args.orf_finder, args.training_type == 'self')
            multi_easy_binning(
                logger,
                args,
                device)

        elif args.cmd == 'concatenate_fasta':
            from .utils import concatenate_fasta
            ofname = concatenate_fasta(args.contig_fasta, args.min_len, args.output, args.separator, args.output_compression)
            logger.info(f'Concatenated contigs written to {ofname}')
        elif args.cmd == 'split_contigs':
            oname = split_contigs(logger, args.contig_fasta, output=args.output, min_length=args.min_len)
            logger.info(f'Split contigs written to {oname}')

        else:
            logger.error(f'Could not handle subcommand {args.cmd}')
            sys.exit(1)

        print('''If you find SemiBin useful, please cite:
        Pan, S.; Zhu, C.; Zhao, XM.; Coelho, LP. A deep siamese neural network improves metagenome-assembled genomes in microbiome datasets across different environments. Nat Commun 13, 2326 (2022). https://doi.org/10.1038/s41467-022-29843-y

        Pan, S.; Zhao, XM; Coelho, LP. SemiBin2: self-supervised contrastive learning leads to better MAGs for short- and long-read sequencing. Bioinformatics Volume 39, Issue Supplement_1, June 2023, Pages i21–i29. https://doi.org/10.1093/bioinformatics/btad209

''')



if __name__ == '__main__':
    main2()
