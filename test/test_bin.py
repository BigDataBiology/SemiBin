from SemiBin.main import binning_short, binning_preprocess, binning_long, collect_sample_bins
from SemiBin.cluster import run_embed_infomap, recluster_bins
from SemiBin.fasta import fasta_iter
from glob import glob
import os
import logging
import pandas as pd
import numpy as np
import argparse
import pytest

def test_bin(tmpdir):
    contig_dict = {h:seq for h,seq in fasta_iter('test/bin_data/input.fasta')}
    args = argparse.Namespace(
        num_process=1,
        max_edges=20,
        max_node=1,
        recluster=True,
        random_seed=None,
        orf_finder='prodigal',
        depth_metabat2=None,
        output_compression='none',
        prodigal_output_faa=None,
        write_pre_reclustering_bins=True,
        output_tag=None,
        )

    odir = f'{tmpdir}/output_test_bin'
    os.makedirs(odir,exist_ok=True)
    binning_short(data='test/bin_data/data.csv',
            logger=logging,
            minfasta=0,
            device='cpu',
            args=args,
            environment=None,
            output=odir,
            binned_length=1000,
            contig_dict=contig_dict,
            model_path='test/bin_data/model.pt',
            )

    assert len(os.listdir(f'{odir}/output_prerecluster_bins')) > 0
    assert len(os.listdir(f'{odir}/output_recluster_bins')) > 0

    contig_bin = pd.read_table(f'{odir}/contig_bins.tsv', index_col=0)
    contig_bin2 = {}
    for f in glob(f'{odir}/output_recluster_bins/*.fa'):
        ix = int(f.split('/')[-1].split('.')[1], 10)
        for h,_ in fasta_iter(f):
            contig_bin2[h] = ix
    assert contig_bin2 == contig_bin['bin'].to_dict()

    odir = f'{tmpdir}/output_test_bin_long'
    os.makedirs(odir, exist_ok=True)
    binning_long(data='test/bin_data/data.csv',
            environment=None,
            minfasta=0,
            logger=logging,
            output=odir,
            args=args,
            binned_length=1000,
            contig_dict=contig_dict,
            device='cpu',
            model_path='test/bin_data/model.pt',
            )

    assert len(os.listdir(f'{odir}/output_bins')) > 0
    contig_bin = pd.read_table(f'{odir}/contig_bins.tsv', index_col=0)
    contig_bin2 = {}
    for f in glob(f'{odir}/output_bins/*.fa'):
        ix = int(f.split('/')[-1].split('.')[1], 10)
        for h,_ in fasta_iter(f):
            contig_bin2[h] = ix
    assert contig_bin2 == contig_bin['bin'].to_dict()



def _bin_args(**kwargs):
    base = dict(
        num_process=1,
        max_edges=20,
        max_node=1,
        recluster=True,
        random_seed=None,
        orf_finder='prodigal',
        depth_metabat2=None,
        output_compression='none',
        prodigal_output_faa=None,
        write_pre_reclustering_bins=False,
        output_tag=None,
        )
    base.update(kwargs)
    return argparse.Namespace(**base)


@pytest.mark.parametrize('recluster,write_pre,expected', [
    (False, False, 'output_bins'),
    (False, True,  'output_bins'),
    (True,  False, 'output_bins'),
    (True,  True,  'output_recluster_bins'),
    ])
@pytest.mark.parametrize('minfasta', [0, 10**9])
def test_binning_short_returns_bin_dir(tmpdir, recluster, write_pre, expected, minfasta):
    # binning_short must return the directory holding the final bins, and
    # that directory must exist even when no bins are produced (minfasta is
    # too large): multi_easy_binning lists it to collect the bins
    contig_dict = {h:seq for h,seq in fasta_iter('test/bin_data/input.fasta')}
    odir = f'{tmpdir}/out'
    os.makedirs(odir)
    bin_dir = binning_short(data='test/bin_data/data.csv',
            logger=logging,
            minfasta=minfasta,
            device='cpu',
            args=_bin_args(recluster=recluster, write_pre_reclustering_bins=write_pre),
            environment=None,
            output=odir,
            binned_length=1000,
            contig_dict=contig_dict,
            model_path='test/bin_data/model.pt',
            )
    assert bin_dir == os.path.join(odir, expected)
    assert os.path.isdir(bin_dir)
    if minfasta == 0:
        assert len(os.listdir(bin_dir)) > 0
    else:
        assert os.listdir(bin_dir) == []


def test_binning_long_returns_bin_dir(tmpdir):
    contig_dict = {h:seq for h,seq in fasta_iter('test/bin_data/input.fasta')}
    odir = f'{tmpdir}/out'
    os.makedirs(odir)
    bin_dir = binning_long(data='test/bin_data/data.csv',
            environment=None,
            minfasta=0,
            logger=logging,
            output=odir,
            args=_bin_args(recluster=False),
            binned_length=1000,
            contig_dict=contig_dict,
            device='cpu',
            model_path='test/bin_data/model.pt',
            )
    assert bin_dir == os.path.join(odir, 'output_bins')
    assert len(os.listdir(bin_dir)) > 0


def test_collect_sample_bins(tmpdir, caplog):
    for sample, bins in [('S1', ['a.fa', 'b.fa']), ('S2', ['a.fa'])]:
        os.makedirs(f'{tmpdir}/{sample}')
        for b in bins:
            with open(f'{tmpdir}/{sample}/{b}', 'w') as f:
                f.write(f'>{sample}_{b}\nACGT\n')
    os.makedirs(f'{tmpdir}/empty')

    bins_dir = f'{tmpdir}/bins'
    # Leftover from a previous run, which must not survive
    os.makedirs(bins_dir)
    with open(f'{bins_dir}/S3_old.fa', 'w') as f:
        f.write('>old\nACGT\n')

    logger = logging.getLogger('test_collect_sample_bins')
    with caplog.at_level(logging.WARNING, logger=logger.name):
        collect_sample_bins(logger, bins_dir,
                            [('S1', f'{tmpdir}/S1'),
                             ('S2', f'{tmpdir}/S2'),
                             ('S3', f'{tmpdir}/empty')])
    assert sorted(os.listdir(bins_dir)) == ['S1_a.fa', 'S1_b.fa', 'S2_a.fa']
    with open(f'{bins_dir}/S1_b.fa') as f:
        assert f.read() == '>S1_b.fa\nACGT\n'
    assert any('Over-writing' in r.message for r in caplog.records)

    # No previous directory: no warning
    caplog.clear()
    bins_dir2 = f'{tmpdir}/bins2'
    with caplog.at_level(logging.WARNING, logger=logger.name):
        collect_sample_bins(logger, bins_dir2, [('S2', f'{tmpdir}/S2')])
    assert os.listdir(bins_dir2) == ['S2_a.fa']
    assert not caplog.records


def test_cluster():
    contig_dict = {h:seq for h,seq in fasta_iter('test/bin_data/input.fasta')}
    is_combined, n_sample, data, model = binning_preprocess(data='test/bin_data/data.csv', depth_metabat2=None, model_path='test/bin_data/model.pt', environment=None, device='cpu')

    _, res = run_embed_infomap(
            logger=logging,
            model=model,
            data=data,
            max_edges=20,
            max_node=1,
            device='cpu',
            is_combined=is_combined,
            num_process=1,
            n_sample=n_sample,
            contig_dict=contig_dict,
            random_seed=None)
    np.testing.assert_array_equal(
            res,
            [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0])

def _renumber_cluster(xs):
    ys = np.zeros_like(xs)
    renumber = {}
    for ix,x in enumerate(xs):
        if x not in renumber:
            renumber[x] = len(renumber)
        ys[ix] = renumber[x]
    return ys

def test_recluster():
    contig_dict = {h:seq for h,seq in fasta_iter('test/bin_data/input.fasta')}

    contig_labels = np.array([0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
                                    1, 1, 1, 1, 1, 1, 1, 1, 1, 1,
                                    2, 2, 2, 2, 2, 2, 2, 2, 2, 2,
                                    0, 0, 0, 0, 0, 0, 0, 0, 0, 0])
    reclustered = recluster_bins(logging,
            data=pd.read_csv('test/bin_data/data.csv', index_col=0),
            embedding=np.load('test/bin_data/embedding.npy'),
            n_sample=1,
            is_combined=False,
            contig_labels=contig_labels,
            contig_dict=contig_dict,
            binned_length=1000,
            orf_finder='prodigal',
            num_process=1,
            minfasta=0,
            random_seed=123)

    # Computed with a previous version
    expected = np.array([ 0,  1,  2,  3,  4,  5,  6,  7,  8,  9, 29, 21, 22, 23, 24, 25, 26,
               26, 28, 27, 30, 31, 32, 33, 34, 35, 36, 37, 38, 39, 10, 11, 12, 13,
               14, 15, 16, 17, 18, 19])

    np.testing.assert_array_equal(
            _renumber_cluster(reclustered),
            _renumber_cluster(expected))


