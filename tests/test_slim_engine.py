"""
Tests for SLiM simulation engine.
"""

import os
import io
import math
from unittest import mock
import numpy as np
from numpy.testing import assert_array_equal
import collections
import re
import logging

import pytest
import tskit
import msprime
import pyslim

import stdpopsim
import stdpopsim.cli
from .test_cli import capture_output

slim_path = os.environ.get("SLIM", "slim")


def count_mut_types(ts):
    assert ts.metadata["SLiM"]["traits"][0]["name"] == "fitnessT"
    md = pyslim.mutation_metadata(ts)
    assert md is not None
    selection_coeffs = [
        stdpopsim.selection_coeff_from_mutation(ts, m, md, False)
        for m in ts.mutations()
    ]
    num_neutral = sum([s == 0 for s in selection_coeffs])
    return [num_neutral, abs(len(selection_coeffs) - num_neutral)]


class TestAPI:
    def test_bad_params(self):
        engine = stdpopsim.get_engine("slim")
        species = stdpopsim.get_species("HomSap")
        contig = species.get_contig("chr1")
        model = stdpopsim.PiecewiseConstantSize(species.population_size)
        samples = {"pop_0": 5}

        for scaling_factor in (0, -1, -1e-6):
            with pytest.raises(ValueError):
                engine.simulate(
                    demographic_model=model,
                    contig=contig,
                    samples=samples,
                    slim_scaling_factor=scaling_factor,
                    dry_run=True,
                )

        for burn_in in (-1, -1e-6):
            with pytest.raises(ValueError):
                engine.simulate(
                    demographic_model=model,
                    contig=contig,
                    samples=samples,
                    slim_burn_in=burn_in,
                    dry_run=True,
                )

    def test_bad_samples(self):
        engine = stdpopsim.get_engine("slim")
        species = stdpopsim.get_species("HomSap")
        contig = species.get_contig("chr1")
        model = stdpopsim.PiecewiseConstantSize(species.population_size)
        samples = [1, 2, ["foo"]]
        with pytest.raises(ValueError, match="Samples must be a dict"):
            engine.simulate(
                demographic_model=model,
                contig=contig,
                samples=samples,
                dry_run=True,
            )
        with pytest.raises(ValueError, match="Samples must be a dict"):
            engine.recap_and_rescale(
                ts=None,
                demographic_model=model,
                contig=contig,
                samples=samples,
            )
        samples = [
            msprime.SampleSet(
                num_samples=2,
                population=0,
                ploidy=3,
            )
        ]
        with pytest.raises(ValueError, match="Sample ploidy other than 1 or 2"):
            engine.simulate(
                demographic_model=model,
                contig=contig,
                samples=samples,
                dry_run=True,
            )

    @pytest.mark.filterwarnings("ignore::stdpopsim.SLiMScalingFactorWarning")
    @pytest.mark.filterwarnings(
        "ignore:.*model has mutation rate.*but this simulation used.*"
    )
    def test_script_generation(self):
        engine = stdpopsim.get_engine("slim")
        species = stdpopsim.get_species("HomSap")
        contig = species.get_contig("chr1")

        model = stdpopsim.PiecewiseConstantSize(species.population_size)
        samples = {"pop_0": 5}
        out, _ = capture_output(
            engine.simulate,
            demographic_model=model,
            contig=contig,
            samples=samples,
            slim_script=True,
        )
        assert "community.registerLateEvent" in out

        model = species.get_demographic_model("AncientEurasia_9K19")
        samples = {
            "Mbuti": 5,
            "LBK": 10,
            "Sardinian": 15,
            "Loschbour": 20,
            "MA1": 25,
            "Han": 30,
            "UstIshim": 35,
        }
        out, _ = capture_output(
            engine.simulate,
            demographic_model=model,
            contig=contig,
            samples=samples,
            slim_script=True,
        )
        assert "community.registerLateEvent" in out

        model = species.get_demographic_model("AmericanAdmixture_4B18")
        samples = {"AFR": 10, "EUR": 10, "ASIA": 10}
        out, _ = capture_output(
            engine.simulate,
            demographic_model=model,
            contig=contig,
            samples=samples,
            slim_script=True,
        )
        assert "community.registerLateEvent" in out

    @pytest.mark.filterwarnings("ignore: Genetic map.*is longer than chromosome length")
    def test_recombination_map(self):
        engine = stdpopsim.get_engine("slim")
        species = stdpopsim.get_species("HomSap")
        contig = species.get_contig("chr21", genetic_map="HapMapII_GRCh37")
        model = stdpopsim.PiecewiseConstantSize(100)
        samples = {"pop_0": 5}
        engine.simulate(
            demographic_model=model,
            contig=contig,
            samples=samples,
            slim_burn_in=0.1,
        )

    @pytest.mark.filterwarnings("ignore::stdpopsim.SLiMScalingFactorWarning")
    def test_simulate(self):
        engine = stdpopsim.get_engine("slim")
        species = stdpopsim.get_species("AraTha")
        contig = species.get_contig(length=26976)
        model = stdpopsim.PiecewiseConstantSize(species.population_size)
        samples = {"pop_0": 5}
        ts = engine.simulate(
            demographic_model=model,
            contig=contig,
            samples=samples,
            slim_scaling_factor=10,
            slim_burn_in=0,
        )
        assert ts.num_samples == 10
        assert all(tree.num_roots <= 1 for tree in ts.trees(root_threshold=2))

    @pytest.mark.filterwarnings("ignore::stdpopsim.SLiMScalingFactorWarning")
    def test_simulate_verbosity(self):
        engine = stdpopsim.get_engine("slim")
        species = stdpopsim.get_species("AraTha")
        contig = species.get_contig(length=26976)
        model = stdpopsim.PiecewiseConstantSize(species.population_size)
        samples = {"pop_0": 5}
        for v in [0, 1, 2, 3]:
            ts = engine.simulate(
                demographic_model=model,
                contig=contig,
                samples=samples,
                slim_scaling_factor=10,
                slim_burn_in=0,
                verbosity=v,
            )
            assert ts.num_samples == 10
            assert all(tree.num_roots <= 1 for tree in ts.trees(root_threshold=2))

    @pytest.mark.filterwarnings("ignore::stdpopsim.SLiMScalingFactorWarning")
    @pytest.mark.filterwarnings("ignore::stdpopsim.DeprecatedFeatureWarning")
    @pytest.mark.filterwarnings(
        "ignore:.*model has mutation rate.*but this simulation used.*"
    )
    def test_recap_and_rescale(self):
        engine = stdpopsim.get_engine("slim")
        species = stdpopsim.get_species("HomSap")
        model = species.get_demographic_model("OutOfAfrica_3G09")
        samples_deprecated = model.get_samples(10, 10, 10)
        samples_dict = {"YRI": 5, "CEU": 5, "CHB": 5}
        for samples in [samples_deprecated, samples_dict]:
            for proportion, seed in zip((0, 1), (1234, 2345)):
                contig = species.get_contig(length=50818)
                # need selected mutations so that SLiM produces some
                contig.add_dme(
                    intervals=np.array([[0, contig.length / 2]], dtype="int"),
                    DME=stdpopsim.DFE(
                        id="test",
                        description="test",
                        long_description="test",
                        mutation_types=[
                            stdpopsim.MutationType(
                                distribution_type="n",
                                distribution_args=[0, 0.01],
                            )
                        ],
                    ),
                )
                if proportion:
                    extended_events = None
                else:
                    extended_events = []
                ts1 = engine.simulate(
                    demographic_model=model,
                    contig=contig,
                    samples=samples,
                    extended_events=extended_events,
                    slim_scaling_factor=10,
                    slim_burn_in=0,
                    seed=seed,
                )
                ts2_headless = engine.simulate(
                    demographic_model=model,
                    contig=contig,
                    samples=samples,
                    extended_events=extended_events,
                    slim_scaling_factor=10,
                    slim_burn_in=0,
                    seed=seed,
                    _recap_and_rescale=False,
                )
                ts2 = engine.recap_and_rescale(
                    ts2_headless,
                    demographic_model=model,
                    contig=contig,
                    samples=samples,
                    extended_events=extended_events,
                    slim_scaling_factor=10,
                    seed=seed,
                )

                tables1 = ts1.dump_tables()
                tables2 = ts2.dump_tables()

                assert tables1.nodes == tables2.nodes
                assert tables1.edges == tables2.edges
                assert tables1.mutations == tables2.mutations

    @pytest.mark.filterwarnings("ignore::stdpopsim.SLiMScalingFactorWarning")
    @pytest.mark.usefixtures("tmp_path")
    def test_recap_and_rescale_on_external_slim_run(self, tmp_path):
        # _SLiMEngine.simulate() adds metadata after SLiM is run.  If we
        # produce a script file, then run with SLiM externally, this metadata
        # would be omitted. We want to check that engine.recap_and_rescale
        # still runs in this case.
        treefile = tmp_path / "foo.trees"
        scriptfile = tmp_path / "slim.script"
        engine = stdpopsim.get_engine("slim")
        species = stdpopsim.get_species("HomSap")
        contig = species.get_contig(length=2489564)
        model = stdpopsim.PiecewiseConstantSize(species.population_size)
        samples = {"pop_0": 5}
        seed = 1024
        out, _ = capture_output(
            engine.simulate,
            demographic_model=model,
            contig=contig,
            samples=samples,
            slim_script=True,
            slim_scaling_factor=10,
            seed=seed,
        )
        # this is for Windows paths; there are two levels of escaping
        # beware: since treefile is a Path object,
        # treefile.replace('foo') does `cp treefile foo`
        treefile_escaped = str(treefile).replace("\\", "\\\\\\\\")
        out = re.sub(
            r'defineConstant."trees_file.+;',
            rf'defineConstant("trees_file", "{treefile_escaped}");',
            out,
        )
        with open(scriptfile, "w") as f:
            f.write(out)
        engine._run_slim(scriptfile, seed=seed)
        ts_external = tskit.load(treefile)
        ts_external = engine.recap_and_rescale(
            ts_external,
            demographic_model=model,
            contig=contig,
            samples=samples,
            slim_scaling_factor=10,
            seed=seed,
        )
        ts_internal = engine.simulate(
            demographic_model=model,
            contig=contig,
            samples=samples,
            slim_scaling_factor=10,
            seed=seed,
        )
        tables1 = ts_external.dump_tables()
        tables2 = ts_internal.dump_tables()
        assert tables1.nodes == tables2.nodes
        assert tables1.edges == tables2.edges
        assert tables1.mutations == tables2.mutations

    def test_recap_start_time(self):
        # check that the correct time to start adding mutations from
        # is actually the value recorded in metadata (whether it is or
        # differs by 1 or 2 depends on the stages in which the simulation
        # is set up and written out; see pyslim:#308
        engine = stdpopsim.get_engine("slim")
        species = stdpopsim.get_species("AnaPla")
        contig = species.get_contig(length=1e3)
        model = stdpopsim.PiecewiseConstantSize(100)
        samples = {"pop_0": 10}
        ts = engine.simulate(
            demographic_model=model,
            contig=contig,
            samples=samples,
            slim_burn_in=3,
            _recap_and_rescale=False,
        )
        root_times = set([ts.node(n).time for t in ts.trees() for n in t.roots])
        assert root_times == set(
            [
                ts.metadata["SLiM"]["cycle"],
            ]
        )

    def test_assert_version_bounds(self):
        engine = stdpopsim.get_engine("slim")
        with mock.patch(
            "stdpopsim.slim_engine._SLiMEngine.get_version", return_value="3.4"
        ):
            with pytest.raises(RuntimeError):
                engine._assert_version_bounds("3.5", None, engine.slim_path())
            with pytest.raises(RuntimeError):
                engine._assert_version_bounds("4.0", None, None)
        with mock.patch(
            "stdpopsim.slim_engine._SLiMEngine.get_version", return_value="5.0"
        ):
            with pytest.raises(RuntimeError):
                engine._assert_version_bounds(None, "5.0", engine.slim_path())
            with pytest.raises(RuntimeError):
                engine._assert_version_bounds(None, "5.0", None)
        with mock.patch(
            "stdpopsim.slim_engine._SLiMEngine.get_version", return_value="4.0"
        ):
            engine._assert_version_bounds("3.5", None, engine.slim_path())
            engine._assert_version_bounds("3.6", None, None)
            engine._assert_version_bounds(None, "5.0", engine.slim_path())
            engine._assert_version_bounds(None, "5.0", None)
            engine._assert_version_bounds("4.0", "5.0", engine.slim_path())
            engine._assert_version_bounds("4.0", "5.0", None)

    def test_stacked_mutations(self):
        # Verify that `count_mut_types` works with stacked mutations, after
        # these have been converted to nucleotides. When it's possible to set
        # the stacking policy to "l" in SLiMv6MutationModel, this test will break
        # and can be removed.
        engine = stdpopsim.get_engine("slim")
        species = stdpopsim.get_species("HomSap")
        contig = species.get_contig(length=10)
        model = stdpopsim.PiecewiseConstantSize(100)
        samples = {"pop_0": 5}
        contig.mutation_rate = 1e-2
        while True:
            ts = engine.simulate(
                demographic_model=model,
                contig=contig,
                samples=samples,
                slim_burn_in=0,
                keep_mutation_ids_as_alleles=False,
            )
            is_stacked = [len(m.metadata["slim_ids"]) > 1 for m in ts.mutations()]
            if any(is_stacked):
                break
        count_mut_types(ts)

    @pytest.mark.filterwarnings("ignore::stdpopsim.SLiMScalingFactorWarning")
    def test_allele_codes(self):
        engine = stdpopsim.get_engine("slim")
        species = stdpopsim.get_species("AraTha")
        contig = species.get_contig("5", left=0, right=100000)
        contig.add_dme(
            intervals=[[0, contig.length // 2]],
            DME=stdpopsim.DFE(
                id="test",
                description="test",
                long_description="test",
                mutation_types=[
                    stdpopsim.MutationType(
                        distribution_type="n",
                        distribution_args=[0, 0.01],
                    )
                ],
            ),
        )
        model = stdpopsim.PiecewiseConstantSize(species.population_size)
        samples = {"pop_0": 5}
        # nucleotides
        ts = engine.simulate(
            demographic_model=model,
            contig=contig,
            samples=samples,
            slim_scaling_factor=10,
            slim_burn_in=0,
        )
        for mut in ts.mutations():
            assert mut.derived_state in "ACGT"
        # slim mutation ids (may be stacked)
        ts = engine.simulate(
            demographic_model=model,
            contig=contig,
            samples=samples,
            keep_mutation_ids_as_alleles=True,
            slim_scaling_factor=10,
            slim_burn_in=0,
        )
        for mut in ts.mutations():
            alleles = mut.derived_state.split(",")
            assert all([x.isnumeric() for x in alleles])


class TestCLI:
    def docmd(self, _cmd):
        cmd = (f"-q -e slim --slim-burn-in 0 {_cmd} -l 0.001 -c chr1 -s 1234").split()
        return capture_output(stdpopsim.cli.stdpopsim_main, cmd)

    def test_script_generation(self):
        out, _ = self.docmd("--slim-script HomSap pop_0:5")
        assert "community.registerLateEvent" in out

        # msprime.MassMigration demographic events, with proportion<1.0
        # low level migration
        out, _ = self.docmd("--slim-script HomSap -d AncientEurasia_9K19 Mbuti:5")
        assert "community.registerLateEvent" in out
        # simultaneous mass migrations, with proportions summing to 1.0
        out, _ = self.docmd("--slim-script HomSap -d AmericanAdmixture_4B18 AFR:5")
        assert "community.registerLateEvent" in out

    @pytest.mark.filterwarnings("ignore::stdpopsim.SLiMScalingFactorWarning")
    @pytest.mark.filterwarnings("ignore:.*has only.*individuals alive")
    @pytest.mark.usefixtures("tmp_path")
    def test_simulate(self, tmp_path):
        saved_slim_env = os.environ.get("SLIM")
        slim_path = os.environ.get("SLIM", "slim")
        fname = tmp_path / "sim1.trees"
        self.docmd(
            f"--slim-scaling-factor 20 --slim-path {slim_path} HomSap "
            f"pop_0:5 -o {fname}"
        )
        ts = tskit.load(fname)
        assert ts.num_samples == 10
        assert all(tree.num_roots == 1 for tree in ts.trees())

        if saved_slim_env is None:
            del os.environ["SLIM"]
        else:
            os.environ["SLIM"] = saved_slim_env

        fname = tmp_path / "sim2.trees"
        self.docmd(f"--slim-scaling-factor 20 HomSap pop_0:5 -o {fname}")
        ts = tskit.load(fname)
        assert ts.num_samples == 10

        # verify sample counts for a multipopulation demographic model
        fname = tmp_path / "sim3.trees"
        cmd = (
            "-q -e slim --slim-scaling-factor 20 --slim-burn-in 0 "
            f"HomSap -o {fname} -l 0.001 -c chr1 -s 1234 "
            "-d OutOfAfrica_3G09 YRI:0 CEU:0 CHB:4"
        ).split()
        capture_output(stdpopsim.cli.stdpopsim_main, cmd)
        ts = tskit.load(fname)
        assert ts.num_populations == 3
        observed_counts = [0, 0, 0]
        for sample in ts.samples():
            observed_counts[ts.get_population(sample)] += 1
        assert observed_counts == [0, 0, 8]
        assert all(tree.num_roots == 1 for tree in ts.trees())

    def verify_slim_sim(self, ts, num_samples):
        assert ts.num_samples == num_samples
        # regions of missing data will have 0 roots
        assert all(tree.num_roots <= 1 for tree in ts.trees(root_threshold=2))
        n_mut_types = count_mut_types(ts)
        assert n_mut_types[0] > 0
        assert n_mut_types[1] > 0

    @pytest.mark.filterwarnings("ignore::stdpopsim.SLiMScalingFactorWarning")
    @pytest.mark.usefixtures("tmp_path")
    def test_dfe_no_demography(self, tmp_path):
        fname = tmp_path / "sim1.trees"
        cmd = (
            f"-q -e slim --slim-scaling-factor 20 --slim-path {slim_path} "
            f"HomSap -c chr22 -l 0.02 -o {fname} --dfe Gamma_K17 -s 24 "
            f"pop_0:5"
        ).split()
        capture_output(stdpopsim.cli.stdpopsim_main, cmd)
        ts = tskit.load(fname)
        self.verify_slim_sim(ts, num_samples=10)

    @pytest.mark.filterwarnings("ignore::stdpopsim.SLiMScalingFactorWarning")
    @pytest.mark.usefixtures("tmp_path")
    def test_dfe_no_interval(self, tmp_path):
        fname = tmp_path / "sim1.trees"
        cmd = (
            f"-q -e slim --slim-scaling-factor 20 --slim-path {slim_path} "
            f"HomSap -c chr22 -l 0.01 -o {fname} --dfe Gamma_K17 -s 984 "
            f"pop_0:5"
        ).split()
        capture_output(stdpopsim.cli.stdpopsim_main, cmd)
        ts = tskit.load(fname)
        self.verify_slim_sim(ts, num_samples=10)

    @pytest.mark.filterwarnings("ignore::stdpopsim.SLiMScalingFactorWarning")
    @pytest.mark.usefixtures("tmp_path")
    def test_dfe_interval(self, tmp_path):
        fname = tmp_path / "sim1.trees"
        cmd = (
            f"-q -e slim --slim-scaling-factor 20 --slim-path {slim_path} "
            f"HomSap -c chr22 -l 0.01 -o {fname} --dfe Gamma_K17 -s 984 "
            f"--dfe-interval 1000,100000 pop_0:5"
        ).split()
        capture_output(stdpopsim.cli.stdpopsim_main, cmd)
        ts = tskit.load(fname)
        self.verify_slim_sim(ts, num_samples=10)

    @pytest.mark.filterwarnings("ignore::stdpopsim.SLiMScalingFactorWarning")
    @pytest.mark.filterwarnings("ignore:.*has only.*individuals alive")
    @pytest.mark.usefixtures("tmp_path")
    def test_dfe_demography(self, tmp_path):
        fname = tmp_path / "sim1.trees"
        cmd = (
            f"-q -e slim --slim-scaling-factor 20 --slim-path {slim_path} "
            f"HomSap -c chr22 -l 0.01 -o {fname} "
            "-d OutOfAfrica_3G09 --dfe Gamma_K17 -s 148 "
            "--dfe-interval 1000,100000 YRI:5"
        ).split()
        capture_output(stdpopsim.cli.stdpopsim_main, cmd)
        ts = tskit.load(fname)
        self.verify_slim_sim(ts, num_samples=10)

    @pytest.mark.filterwarnings("ignore::stdpopsim.SLiMScalingFactorWarning")
    @pytest.mark.usefixtures("tmp_path")
    def test_dfe_annotation(self, tmp_path):
        fname = tmp_path / "sim1.trees"
        cmd = (
            f"-q -e slim --slim-scaling-factor 20 --slim-path {slim_path} "
            f"HomSap -c chr22 -o {fname} --dfe Gamma_K17 -s 913 "
            "--left 15000000 --right 18000000 "
            "--dfe-annotation ensembl_havana_104_CDS pop_0:5"
        ).split()
        capture_output(stdpopsim.cli.stdpopsim_main, cmd)
        ts = tskit.load(fname)
        self.verify_slim_sim(ts, num_samples=10)

    # tmp_path is a pytest fixture
    @pytest.mark.filterwarnings("ignore::stdpopsim.SLiMScalingFactorWarning")
    def test_dfe_bed_file(self, tmp_path):
        lines = [
            "\t".join(["chr22", "100000", "145000"]),
            "\t".join(["chr22", "150000", "302425"]),
        ]
        bedfile = open(tmp_path / "ex.bed", "w")
        for lin in lines:
            bedfile.write(lin + "\n")
        bedfile.close()
        fname = tmp_path / "sim.trees"
        cmd = (
            f"-q -e slim --slim-scaling-factor 20 --slim-path {slim_path} "
            f"HomSap -c chr22 -s 1234 -l 0.01 -o {fname} --dfe Gamma_K17 -s 183 "
            f"--dfe-bed-file {tmp_path / 'ex.bed'} pop_0:5"
        ).split()
        capture_output(stdpopsim.cli.stdpopsim_main, cmd)
        ts = tskit.load(fname)
        self.verify_slim_sim(ts, num_samples=10)

    @pytest.mark.filterwarnings("ignore::stdpopsim.SLiMScalingFactorWarning")
    @pytest.mark.usefixtures("tmp_path")
    def test_chromosomal_segment(self, tmp_path):
        fname = tmp_path / "sim1.trees"
        left = 101024
        right = 200111
        sp = "HomSap"
        chrom = "chr22"
        cmd = (
            f"-q -e slim --slim-scaling-factor 20 --slim-path {slim_path} "
            f"{sp} -c {chrom} --left {left} --right {right} -o {fname} "
            f"--dfe Gamma_K17 -s 24 pop_0:5"
        ).split()
        capture_output(stdpopsim.cli.stdpopsim_main, cmd)
        ts = tskit.load(fname)
        species = stdpopsim.get_species(sp)
        contig = species.get_contig(chrom)
        assert ts.sequence_length == contig.length
        self.verify_slim_sim(ts, num_samples=10)

    @pytest.mark.filterwarnings("ignore::stdpopsim.SLiMScalingFactorWarning")
    @pytest.mark.usefixtures("tmp_path")
    def test_chromosomal_segment_with_dfe_interval(self, tmp_path):
        fname = tmp_path / "sim1.trees"
        left = 101024
        right = 200111
        dfe_left = left - 5000
        dfe_right = left + 90000
        sp = "HomSap"
        chrom = "chr21"
        cmd = (
            f"-q -e slim --slim-scaling-factor 20 --slim-path {slim_path} "
            f"{sp} -c {chrom} --left {left} --right {right} -o {fname} "
            f"--dfe Gamma_K17 -s 984 --dfe-interval {dfe_left},{dfe_right} "
            f"pop_0:5"
        ).split()
        capture_output(stdpopsim.cli.stdpopsim_main, cmd)
        ts = tskit.load(fname)
        species = stdpopsim.get_species(sp)
        contig = species.get_contig(chrom)
        assert ts.sequence_length == contig.length
        self.verify_slim_sim(ts, num_samples=10)

    @pytest.mark.filterwarnings("ignore::stdpopsim.SLiMScalingFactorWarning")
    def test_chromosomal_segment_with_dfe_bed_file(self, tmp_path):
        left = 101024
        right = 300111
        sp = "HomSap"
        chrom = "chr19"
        lines = [
            "\t".join(["chr22", "100000", "145000"]),
            "\t".join(["chr22", "150000", "302425"]),
        ]
        bedfile = open(tmp_path / "ex.bed", "w")
        for lin in lines:
            bedfile.write(lin + "\n")
        bedfile.close()
        fname = tmp_path / "sim.trees"
        cmd = (
            f"-q -e slim --slim-scaling-factor 20 --slim-path {slim_path} "
            f"{sp} -c {chrom} -s 1234 --left {left} --right {right} -o {fname} "
            f"--dfe Gamma_K17 -s 183 --dfe-bed-file {tmp_path / 'ex.bed'} "
            f"pop_0:5"
        ).split()
        capture_output(stdpopsim.cli.stdpopsim_main, cmd)
        ts = tskit.load(fname)
        species = stdpopsim.get_species(sp)
        contig = species.get_contig(chrom)
        assert ts.sequence_length == contig.length
        self.verify_slim_sim(ts, num_samples=10)

    @pytest.mark.filterwarnings("ignore::stdpopsim.SLiMScalingFactorWarning")
    @pytest.mark.usefixtures("tmp_path")
    def test_chromosomal_segment_with_dfe_annotation(self, tmp_path):
        left = 37500000
        right = 48000000
        sp = "HomSap"
        chrom = "chr18"
        fname = tmp_path / "sim1.trees"
        cmd = (
            f"-q -e slim --slim-scaling-factor 20 --slim-path {slim_path} "
            f"{sp} -c {chrom} --left {left} --right {right} -o {fname} "
            f"--dfe Gamma_K17 -s 913 --dfe-annotation ensembl_havana_104_CDS "
            f"pop_0:5"
        ).split()
        capture_output(stdpopsim.cli.stdpopsim_main, cmd)
        ts = tskit.load(fname)
        species = stdpopsim.get_species(sp)
        contig = species.get_contig(chrom)
        assert ts.sequence_length == contig.length
        self.verify_slim_sim(ts, num_samples=10)

    @pytest.mark.filterwarnings("ignore::stdpopsim.SLiMScalingFactorWarning")
    @pytest.mark.usefixtures("tmp_path")
    def test_errors(self, tmp_path):
        lines = [
            "\t".join(["chr22", "100000", "145000"]),
            "\t".join(["chr22", "150000", "302425"]),
        ]
        bedfile = open(tmp_path / "ex.bed", "w")
        for lin in lines:
            bedfile.write(lin + "\n")
        bedfile.close()
        fname = tmp_path / "sim.trees"
        base_cmd = (
            f"-q -e slim --slim-scaling-factor 20 --slim-path {slim_path} "
            f"HomSap -c chr22 -s 1234 -l 0.01 -o {fname} "
            f"-d OutOfAfrica_3G09 YRI:5 "
        )

        # Intervals but no DFE
        cmd = (base_cmd + "--dfe-interval 1000,100000").split()
        with pytest.raises(
            SystemExit, match="interval has been assigned " "without a DFE"
        ):
            capture_output(stdpopsim.cli.stdpopsim_main, cmd)

        # Annotation but no DFE
        cmd = (base_cmd + "--dfe-annotation ensembl_havana_104_exons").split()
        with pytest.raises(
            SystemExit, match="A DFE annotation has been assigned without a DFE."
        ):
            capture_output(stdpopsim.cli.stdpopsim_main, cmd)

        # bed file but no DFE
        cmd = (base_cmd + f"--dfe-bed-file {tmp_path / 'ex.bed'}").split()
        with pytest.raises(
            SystemExit, match="A DFE bed file has been assigned without a DFE."
        ):
            capture_output(stdpopsim.cli.stdpopsim_main, cmd)

        # annotation and dfe interval
        cmd = (
            base_cmd + "--dfe Gamma_K17 "
            "--dfe-interval 999,1000 "
            "--dfe-annotation ensembl_havana_104_exons"
        ).split()
        with pytest.raises(
            SystemExit, match="A DFE annotation and a DFE interval have been"
        ):
            capture_output(stdpopsim.cli.stdpopsim_main, cmd)

        # bed file and interval
        cmd = (
            base_cmd + "--dfe Gamma_K17 "
            "--dfe-interval 999,1000 "
            f"--dfe-bed-file {tmp_path / 'ex.bed'}"
        ).split()
        with pytest.raises(
            SystemExit, match="A DFE bed file and a DFE interval have been"
        ):
            capture_output(stdpopsim.cli.stdpopsim_main, cmd)

        # bed file and annotation
        cmd = (
            base_cmd + "--dfe Gamma_K17 "
            f"--dfe-bed-file {tmp_path / 'ex.bed'} "
            "--dfe-annotation ensembl_havana_104_exons"
        ).split()
        with pytest.raises(SystemExit, match="A DFE bed file and a DFE annotation"):
            capture_output(stdpopsim.cli.stdpopsim_main, cmd)

        # keep mutation ids as alleles without slim engine
        cmd = (
            f"-q -e msprime HomSap -c chr22 -s 1234 -l 0.01 -o {fname} "
            f"-d OutOfAfrica_3G09 --keep-mutation-ids-as-alleles YRI:5"
        ).split()
        with pytest.raises(SystemExit, match="only applies to the SLiM engine"):
            capture_output(stdpopsim.cli.stdpopsim_main, cmd)

    @mock.patch("stdpopsim.slim_engine._SLiMEngine.get_version", return_value="6.99")
    @pytest.mark.usefixtures("tmp_path")
    def test_dry_run(self, _mocked_get_version, tmp_path):
        fname = tmp_path / "sim1.trees"
        # --dry-run should run slim, but not create an output file.
        with mock.patch("subprocess.Popen", autospec=True) as mocked_popen:
            # Popen is used as a context manager, so we frob the return value
            # of the returned context manager, rather than the Popen mock itself.
            proc = mocked_popen.return_value.__enter__.return_value
            proc.returncode = 0
            proc.stdout = io.StringIO()
            proc.stderr = io.StringIO()
            self.docmd(f"HomSap pop_0:5 --dry-run -o {fname}")
        mocked_popen.assert_called_once()
        slim_path = os.environ.get("SLIM", "slim")
        assert slim_path in mocked_popen.call_args[0][0]
        fname = tmp_path / "sim2.trees"
        self.docmd(f"HomSap pop_0:5 --dry-run -o {fname}")
        assert not os.path.isfile(fname)

    def test_bad_slim_environ_var(self):
        saved_slim_env = os.environ.get("SLIM")

        os.environ["SLIM"] = "nonexistent"
        with pytest.raises(FileNotFoundError):
            self.docmd("HomSap pop_0:5")

        if saved_slim_env is None:
            del os.environ["SLIM"]
        else:
            os.environ["SLIM"] = saved_slim_env

    def test_bad_slim_path(self):
        saved_slim_env = os.environ.get("SLIM")

        with pytest.raises(FileNotFoundError):
            self.docmd("--slim-path nonexistent HomSap pop_0:5")

        if saved_slim_env is None:
            del os.environ["SLIM"]
        else:
            os.environ["SLIM"] = saved_slim_env


class TestWarningsAndErrors:
    """
    Checks that warning messages are printed when appropriate.
    """

    def triplet_diploid(self):
        engine = stdpopsim.get_engine("slim")
        species = stdpopsim.get_species("HomSap")
        contig = species.get_contig(length=50818)
        return engine, species, contig

    def triplet_haploid(self):
        engine = stdpopsim.get_engine("slim")
        species = stdpopsim.get_species("EscCol")
        contig = species.get_contig(length=4642)
        return engine, species, contig

    @pytest.mark.filterwarnings("error::stdpopsim.SLiMOddSampleWarning")
    @pytest.mark.filterwarnings(
        "ignore:.*model has mutation rate.*but this simulation used.*"
    )
    def test_no_odd_sample_warning_for_even_samples(self):
        engine, species, contig = self.triplet_haploid()
        model = stdpopsim.PiecewiseConstantSize(100)
        samples = {"pop_0": 4}
        engine.simulate(
            demographic_model=model,
            contig=contig,
            samples=samples,
            dry_run=True,
        )

    def test_odd_sample_warning(self):
        engine, species, contig = self.triplet_haploid()
        model = stdpopsim.PiecewiseConstantSize(100)
        samples = {"pop_0": 5}
        with pytest.warns(stdpopsim.SLiMOddSampleWarning):
            engine.simulate(
                demographic_model=model,
                contig=contig,
                samples=samples,
                dry_run=True,
            )

        model = stdpopsim.IsolationWithMigration(100, 100, 100, 100, 0.1, 0.1)
        samples = {"pop1": 2, "pop2": 5}
        with pytest.warns(stdpopsim.SLiMOddSampleWarning):
            engine.simulate(
                demographic_model=model,
                contig=contig,
                samples=samples,
                dry_run=True,
            )

    @pytest.mark.filterwarnings("ignore::stdpopsim.SLiMScalingFactorWarning")
    def test_bad_population_size_addSubPop_warning(self):
        engine, species, contig = self.triplet_diploid()
        model = stdpopsim.PiecewiseConstantSize(100)
        samples = {"pop_0": 1}

        with pytest.warns(
            stdpopsim.UnspecifiedSLiMWarning, match="has only.*individuals alive"
        ):
            engine.simulate(
                demographic_model=model,
                contig=contig,
                samples=samples,
                slim_scaling_factor=10,
                dry_run=True,
            )

    @pytest.mark.filterwarnings("ignore::stdpopsim.SLiMScalingFactorWarning")
    def test_no_populations_in_generation1_error(self):
        engine, species, contig = self.triplet_diploid()
        model = stdpopsim.PiecewiseConstantSize(100)
        samples = {"pop_0": 1}

        with pytest.raises(stdpopsim.SLiMException, match="is zero at tick 1"):
            engine.simulate(
                demographic_model=model,
                contig=contig,
                samples=samples,
                slim_scaling_factor=300,
                dry_run=True,
            )

    @pytest.mark.filterwarnings("ignore::stdpopsim.SLiMScalingFactorWarning")
    def test_bad_population_size_addSubpopSplit_warning(self):
        engine, species, contig = self.triplet_diploid()
        model = stdpopsim.IsolationWithMigration(
            NA=1000, N1=100, N2=1000, T=1000, M12=0, M21=0
        )
        samples = {"pop1": 1}
        with pytest.warns(
            stdpopsim.UnspecifiedSLiMWarning, match="has only.*individuals alive"
        ):
            engine.simulate(
                demographic_model=model,
                contig=contig,
                samples=samples,
                slim_scaling_factor=10,
                dry_run=True,
            )

    @pytest.mark.filterwarnings("ignore::stdpopsim.SLiMScalingFactorWarning")
    @pytest.mark.filterwarnings("ignore:.*has only.*individuals alive")
    def test_bad_population_size_addSubpopSplit_error(self):
        engine, species, contig = self.triplet_diploid()
        model = stdpopsim.IsolationWithMigration(
            NA=1000, N1=100, N2=1000, T=1000, M12=0, M21=0
        )
        samples = {"pop1": 1}
        with pytest.raises(stdpopsim.SLiMException):
            engine.simulate(
                demographic_model=model,
                contig=contig,
                samples=samples,
                slim_scaling_factor=300,
                dry_run=True,
            )

    @pytest.mark.filterwarnings("ignore::stdpopsim.SLiMScalingFactorWarning")
    def test_bad_population_size_setSubpopulationSize_warning(self):
        engine, species, contig = self.triplet_diploid()
        model = stdpopsim.PiecewiseConstantSize(100, (1000, 1000))
        samples = {"pop_0": 1}
        with pytest.warns(
            stdpopsim.UnspecifiedSLiMWarning, match="has only.*individuals alive"
        ):
            engine.simulate(
                demographic_model=model,
                contig=contig,
                samples=samples,
                slim_scaling_factor=10,
                dry_run=True,
            )

    @pytest.mark.filterwarnings("ignore::stdpopsim.SLiMScalingFactorWarning")
    @pytest.mark.filterwarnings("ignore:.*has only.*individuals alive")
    def test_bad_population_size_setSubpopulationSize_error(self):
        engine, species, contig = self.triplet_diploid()
        model = stdpopsim.PiecewiseConstantSize(100, (1000, 1000))
        samples = {"pop_0": 1}
        with pytest.raises(stdpopsim.SLiMException):
            engine.simulate(
                demographic_model=model,
                contig=contig,
                samples=samples,
                slim_scaling_factor=200,
                dry_run=True,
            )

    @pytest.mark.filterwarnings("ignore::stdpopsim.SLiMScalingFactorWarning")
    def test_sample_size_too_big_error(self):
        engine, species, contig = self.triplet_diploid()
        model = stdpopsim.PiecewiseConstantSize(1000)
        samples = {"pop_0": 150}

        with pytest.raises(stdpopsim.SLiMException):
            engine.simulate(
                demographic_model=model,
                contig=contig,
                samples=samples,
                slim_scaling_factor=10,
                dry_run=True,
            )

    def exp_decline(self, N0=100, N1=1000, T=1000):
        """
        One population model with exponential decline in population size.
        Used for testing that growth rates are handled appropriately.
        """
        r = math.log(N0 / N1) / T
        pop_0 = stdpopsim.models.Population(id="pop_0", description="")
        return stdpopsim.DemographicModel(
            id="exp_decline",
            description="exp_decline",
            long_description="exp_decline",
            populations=[pop_0],
            generation_time=1,
            population_configurations=[
                msprime.PopulationConfiguration(
                    initial_size=N0,
                    growth_rate=r,
                    metadata=pop_0.asdict(),
                )
            ],
            demographic_events=[
                msprime.PopulationParametersChange(
                    time=T, initial_size=N1, growth_rate=0, population_id=0
                ),
            ],
        )

    @pytest.mark.filterwarnings("ignore::stdpopsim.SLiMScalingFactorWarning")
    def test_bad_population_size_exp_decline_warning(self):
        engine, species, contig = self.triplet_diploid()
        model = self.exp_decline()
        samples = {"pop_0": 1}
        with pytest.warns(
            stdpopsim.UnspecifiedSLiMWarning, match="has only.*individuals alive"
        ):
            engine.simulate(
                demographic_model=model,
                contig=contig,
                samples=samples,
                slim_scaling_factor=10,
                dry_run=True,
            )

    @pytest.mark.filterwarnings("ignore::stdpopsim.SLiMScalingFactorWarning")
    @pytest.mark.filterwarnings("ignore:.*has only.*individuals alive")
    def test_bad_population_size_exp_decline_error(self):
        engine, species, contig = self.triplet_diploid()
        model = self.exp_decline()
        samples = {"pop_0": 1}
        with pytest.raises(stdpopsim.SLiMException):
            engine.simulate(
                demographic_model=model,
                contig=contig,
                samples=samples,
                slim_scaling_factor=200,
                dry_run=False,
            )

    @pytest.mark.filterwarnings("ignore::stdpopsim.SLiMScalingFactorWarning")
    @pytest.mark.filterwarnings("ignore:.*has only.*individuals alive")
    def test_sample_size_too_big_exp_decline_error(self):
        engine, species, contig = self.triplet_diploid()
        model = self.exp_decline()
        samples = {"pop_0": 15}

        with pytest.raises(stdpopsim.SLiMException):
            engine.simulate(
                demographic_model=model,
                contig=contig,
                samples=samples,
                slim_scaling_factor=10,
                dry_run=True,
            )

    @pytest.mark.filterwarnings("error::stdpopsim.SLiMScalingFactorWarning")
    def test_no_warning_when_not_scaling(self):
        engine, species, contig = self.triplet_diploid()
        model = stdpopsim.PiecewiseConstantSize(10000)
        samples = {"pop_0": 50}
        engine.simulate(
            demographic_model=model,
            contig=contig,
            samples=samples,
            dry_run=True,
        )

        engine.simulate(
            demographic_model=model,
            contig=contig,
            samples=samples,
            dry_run=True,
            slim_scaling_factor=1,
        )

        engine.simulate(
            demographic_model=model,
            contig=contig,
            samples=samples,
            dry_run=True,
            slim_scaling_factor=1.0,
        )

    @pytest.mark.parametrize("scaling_factor", [2, 4.3])
    def test_warning_when_scaling(self, scaling_factor):
        engine, species, contig = self.triplet_diploid()
        model = stdpopsim.PiecewiseConstantSize(10000)
        samples = {"pop_0": 50}
        with pytest.warns(stdpopsim.SLiMScalingFactorWarning):
            engine.simulate(
                demographic_model=model,
                contig=contig,
                samples=samples,
                slim_scaling_factor=scaling_factor,
                dry_run=True,
            )


class TestSlimAvailable:
    """
    Checks whether SLiM is available or not.
    """

    def test_parser_has_options(self):
        parser = stdpopsim.cli.stdpopsim_cli_parser()
        with mock.patch("sys.exit", autospec=True):
            _, stderr = capture_output(parser.parse_args, ["--help"])


def get_test_contig(
    spp="HomSap",
    length=50818,
):
    species = stdpopsim.get_species(spp)
    contig = species.get_contig(length=length)
    return contig


class PiecewiseConstantSizeMixin(object):
    """
    Mixin that sets up a simple demographic model used by multiple unit tests.
    """

    N0 = 1000  # size in the present
    N1 = 500  # ancestral size
    T = 500  # generations since size change occurred
    T_mut = 300  # introduce a mutation at this generation
    model = stdpopsim.PiecewiseConstantSize(N0, (T, N1))
    model.generation_time = 1
    samples = {"pop_0": 50}
    contig = get_test_contig()
    mut_id = "mut"
    contig.add_single_site(
        id=mut_id,
        coordinate=100,
        description="🧬",
        long_description="👽",
    )

    def allele_frequency(self, ts):
        """
        Get the allele frequency of the drawn mutation.
        """
        # surely there's a simpler way!
        assert ts.num_mutations == 1
        alive = ts.samples(time=0)
        mut = next(ts.mutations())
        tree = ts.at(ts.site(mut.site).position)
        have_mut = [u for u in alive if tree.is_descendant(u, mut.node)]
        af = len(have_mut) / len(alive)
        return af


class TestRecombinationMap(PiecewiseConstantSizeMixin):
    def verify_recombination_map(self, contig, ts):
        Q = ts.metadata["SLiM"]["user_metadata"]["Q"]
        ends = ts.metadata["SLiM"]["user_metadata"]["recombination_ends"]
        rates = ts.metadata["SLiM"]["user_metadata"]["recombination_rates"]
        rm = contig.recombination_map
        rm_rates = rm.rate.copy()
        rm_rates[np.isnan(rm_rates)] = 0.0
        rescaled_rates = (1 - (1 - 2 * rm_rates) ** Q) / 2
        assert np.allclose(ends, rm.right - 1)
        assert np.allclose(rates, rescaled_rates)
        # check we have no recombinations where they aren't allowed
        # ... and we need zero rates for this to be a good check
        assert np.min(rm_rates) == 0
        breaks = [x for x in ts.breakpoints() if x > 0 and x < ts.sequence_length]
        # this will have rm.position[i-1] <= breaks < rm.position[i]
        i = np.searchsorted(
            rm.position,
            breaks,
            side="right",
        )
        assert np.max(i) < rm.num_intervals
        assert np.min(i) > 0
        assert np.all(rm.rate[i - 1] > 0)

    @pytest.mark.parametrize("Q", [1, 12])
    def test_chr1(self, Q):
        engine = stdpopsim.get_engine("slim")
        species = stdpopsim.get_species("HomSap")
        contig = species.get_contig("chr1", genetic_map="HapMapII_GRCh38")
        model = stdpopsim.PiecewiseConstantSize(100)
        samples = {"pop_0": 5}
        ts = engine.simulate(
            demographic_model=model,
            contig=contig,
            samples=samples,
            slim_burn_in=0.1,
            verbosity=3,
            seed=888,
        )
        self.verify_recombination_map(contig, ts)

    def test_off_by_one(self):
        # make an extreme example that tests whether we've got the endpoints
        # of recombination rates right
        engine = stdpopsim.get_engine("slim")
        species = stdpopsim.get_species("AraTha")
        contig = species.get_contig("5")
        midpoint = int(contig.length / 2)
        contig.recombination_map = msprime.RateMap(
            position=np.array([0.0, midpoint, midpoint + 1, contig.length]),
            rate=np.array([0.0, 0.1, 0.0]),
        )
        model = stdpopsim.PiecewiseConstantSize(100)
        samples = {"pop_0": 5}
        ts = engine.simulate(
            demographic_model=model,
            contig=contig,
            samples=samples,
            slim_burn_in=0.1,
            verbosity=3,
            seed=456,
        )
        self.verify_recombination_map(contig, ts)
        assert list(ts.breakpoints()) == [0.0, midpoint, contig.length]

    def test_not_simulated_outside_region(self):
        # test that when left, right are specified
        # we legit don't simulate anything outside that region
        species = stdpopsim.get_species("AraTha")
        model = stdpopsim.PiecewiseConstantSize(100)
        samples = {"pop_0": 50}

        left, right = 100000, 900000
        contig = species.get_contig("1", left=left, right=right)
        dfe = species.get_dfe("GammaAdditive_H18")
        exons = species.get_annotations("araport_11_exons")
        exon_intervals = exons.get_chromosome_annotations("1")
        contig.add_dme(intervals=exon_intervals, DME=dfe)

        engine = stdpopsim.get_engine("slim")
        ts = engine.simulate(
            model,
            contig,
            samples,
            seed=236,
            slim_burn_in=100,
        )

        assert ts.sequence_length > right
        assert ts.num_sites > 0
        assert left in ts.breakpoints()
        assert right in ts.breakpoints()
        assert left <= min(ts.sites_position)
        assert max(ts.sites_position) < right
        assert ts.num_trees > 2
        for t in ts.trees(root_threshold=2):
            tl, tr = t.interval
            if tl > right or tr < left:
                assert t.num_roots == 0


class TestGenomicElementTypes(PiecewiseConstantSizeMixin):

    mut_params = {
        "f": ([-0.1], [0]),
        "g": ([-0.1, 0.1], [1, 2]),
        "e": ([0.1],),
        "n": ([-0.1, 0.2],),
        "w": ([0.1, 0.4],),
        "lp": ([-5, 0.2],),
        "ln": ([-5, 0.2],),
    }
    example_mut_types = [("f", stdpopsim.MutationType())] + [
        (t, stdpopsim.MutationType(distribution_type=t, distribution_args=p))
        for t, params in mut_params.items()
        for p in params
    ]
    for dcl, dcb in [([0.0, 1.0], [0.0]), ([-0.2, 1.4, 0.5], [-0.1, 0.1])]:
        for t in ("f", "e", "n"):
            mt = stdpopsim.MutationType(
                distribution_type=t,
                distribution_args=mut_params[t][0],
                dominance_coeff_list=dcl,
                dominance_coeff_breaks=dcb,
            )
            example_mut_types.append((t, mt))
    assert len(example_mut_types) == 16

    def get_example_dfes(self):
        # this is in a function because scoping is weird
        example_dfes = [
            stdpopsim.dfe.neutral_dfe(),
            stdpopsim.DFE(
                id="simple",
                description="just one mut type",
                long_description="🐺 🦊 🐕 🦝 🦮 🐩",
                mutation_types=[self.example_mut_types[4][1]],
            ),
            stdpopsim.DFE(
                id="less_simple",
                description="two mutation types",
                long_description="🦕 🦖 🐳 🐋 🐬 🦭🐠 🐡 🦈 🐙",
                proportions=[0.5, 0.5],
                mutation_types=[m for _, m in self.example_mut_types[2:4]],
            ),
            stdpopsim.DFE(
                id="everything",
                description="all of them",
                long_description="this has one of each distribution type",
                proportions=[
                    2
                    * j
                    / (len(self.example_mut_types) * (len(self.example_mut_types) - 1))
                    for j in range(len(self.example_mut_types))
                ],
                mutation_types=[m for _, m in self.example_mut_types],
            ),
        ]
        return example_dfes

    def test_slim_simulates_dfes(self):
        contig = get_test_contig()
        # make theta = 40
        contig.mutation_rate = 20 / (1000 * contig.recombination_map.sequence_length)
        dfes = [
            stdpopsim.DFE(
                id=str(j),
                description=f"mut_{j}",
                long_description=f"mut_{j}",
                mutation_types=[mt],
            )
            for j, (_, mt) in enumerate(self.example_mut_types)
        ]
        n = len(dfes)
        breaks = np.linspace(0, contig.length, n + 1)
        for j, dfe in enumerate(dfes):
            interval = [breaks[j], breaks[j + 1]]
            print(j, interval)
            contig.add_dme(intervals=np.array([interval], dtype="int"), DME=dfe)
        engine = stdpopsim.get_engine("slim")
        ts = engine.simulate(
            demographic_model=self.model,
            contig=contig,
            samples=self.samples,
            seed=124,
            verbosity=3,
        )
        for j, (t, mt) in enumerate(self.example_mut_types):
            sites = np.where(
                np.logical_and(
                    ts.tables.sites.position >= breaks[j],
                    ts.tables.sites.position < breaks[j + 1],
                )
            )[0]
            assert len(sites) > 0
            mut_metadata = pyslim.mutation_metadata(ts)
            assert ts.metadata["SLiM"]["traits"][0]["name"] == "fitnessT"
            for k in sites:
                s = ts.site(k)
                for mut in s.mutations:
                    for slim_idx in mut.metadata["slim_ids"]:
                        md = mut_metadata[slim_idx]
                        sel_coeff = md["per_trait"][0]["effect_size"]
                        if not mt.is_neutral:
                            assert sel_coeff != 0
                        if t == "lp":
                            assert sel_coeff > 0
                        elif t == "ln":
                            assert sel_coeff < 0

    def slim_metadata_key0(self, metadata, key):
        # Everything in SLiM is a vector, so you can't just put a singleton
        # into the JSON dictionary, you've got to have a vector of length 1;
        # so this method is in place of doing `metadata[key][0]` a lot:
        # see discussion at https://github.com/MesserLab/SLiM/issues/236
        assert key in metadata and len(metadata[key]) == 1
        return metadata[key][0]

    def verify_rates_match(self, match_rate, intervals, slim_rates, slim_ends):
        for left, right in intervals:
            for rate, end in zip(slim_rates, slim_ends):
                # SLiM's endpoints are inclusive
                if left <= end:
                    assert np.isclose(rate, match_rate)
                if right - 1 <= end:
                    break
            assert right - 1 <= end

    def verify_mutation_rates(self, contig, ts):
        # compare information about the mutation rate map as recorded
        # by SLiM itself in metadata to what we think it should be
        mut_rate_metadata = self.slim_metadata_key0(
            ts.metadata["SLiM"]["user_metadata"], "mutationRates"
        )
        slim_rates = mut_rate_metadata["rates"]
        slim_ends = mut_rate_metadata["ends"]
        Q = self.slim_metadata_key0(ts.metadata["SLiM"]["user_metadata"], "Q")

        for dfe, intervals in zip(contig.dme_list, contig.interval_list):
            prop_nonneutral = 0.0
            for mt, p in zip(dfe.mutation_types, dfe.proportions):
                if not mt.is_neutral:
                    prop_nonneutral += p
            mut_rate = contig.mutation_rate * prop_nonneutral * Q
            self.verify_rates_match(mut_rate, intervals, slim_rates, slim_ends)

        # also verify any bits not covered by DFEs have no mutations
        empty_intervals = np.array([[0, int(contig.length)]], dtype="int")
        for intervals in contig.interval_list:
            empty_intervals = stdpopsim.utils.mask_intervals(
                empty_intervals,
                intervals,
            )
        self.verify_rates_match(0.0, empty_intervals, slim_rates, slim_ends)

    def verify_dfes_metadata(self, ts, ge_types):
        def _slim_proportions(dfe):
            is_dfe_neutral = True
            for mt in dfe["mutation_types"]:
                is_dfe_neutral &= mt["is_neutral"]
            # Recall a mutation type will have proportion 0.0 in SLiM if it is
            # neutral and not all the mutation types in the corresponding DFE are
            # neutral. SLiM does not allow a genomicElementType to have all 0.0
            # proportions.
            prop_list = []
            for prop, mt in zip(dfe["proportions"], dfe["mutation_types"]):
                first_mt = True
                for i in mt["slim_mutation_type_id"]:
                    nonzero_prop = (
                        (not mt["is_neutral"]) or is_dfe_neutral
                    ) and first_mt
                    prop_list.append(prop if nonzero_prop else 0.0)
                    first_mt = False
            return prop_list

        for i, dfe in enumerate(ts.metadata["stdpopsim"]["DFEs"]):
            if dfe["id"] == "recapitation":
                continue
            ge = self.slim_metadata_key0(ge_types, str(i))
            int_ends = []
            int_starts = []
            for inter in dfe["intervals"]:
                int_starts.append(inter[0])
                # in SLiM ends are inclusive
                int_ends.append(inter[1] - 1)
            ge_from_meta = {
                "intervalEnds": int_ends,
                "intervalStarts": int_starts,
                "mutationFractions": _slim_proportions(dfe),
                "mutationTypes": [
                    mid
                    for mt in dfe["mutation_types"]
                    for mid in mt["slim_mutation_type_id"]
                ],
            }
            assert ge == ge_from_meta

    def verify_discretized_dominance(self, contig, ts):
        # check that the dummy first mutation type of discretized
        # h-s relationship mutation types are absent
        mut_type_counts = collections.Counter(
            x["mutation_type"] for x in ts.metadata["SLiM_mutation_list"]
        )
        metadata_ids = [x["id"] for x in ts.metadata["stdpopsim"]["DFEs"]]
        slim_mt_info = ts.metadata["SLiM"]["user_metadata"]["mutationTypes"][0]
        has_recap = metadata_ids[-1] == "recapitation"
        slim_to_mt_map = {}
        assert len(contig.dme_list) + has_recap == len(ts.metadata["stdpopsim"]["DFEs"])
        for dfe, ts_metadata in zip(contig.dme_list, ts.metadata["stdpopsim"]["DFEs"]):
            assert dfe.id == ts_metadata["id"]
            assert len(dfe.mutation_types) == len(ts_metadata["mutation_types"])
            for mt, md in zip(dfe.mutation_types, ts_metadata["mutation_types"]):
                if mt.dominance_coeff_list is not None:
                    assert len(mt.dominance_coeff_list) + 1 == len(
                        md["slim_mutation_type_id"]
                    )
                    first_type = md["slim_mutation_type_id"][0]
                    assert mut_type_counts[first_type] == 0
                    for h, k in zip(
                        mt.dominance_coeff_list, md["slim_mutation_type_id"][1:]
                    ):
                        assert str(k) in slim_mt_info
                        assert np.allclose(
                            slim_mt_info[str(k)][0]["dominanceCoeff"][0]["fitnessT"], h
                        )
                        slim_to_mt_map[k] = mt

    def verify_genomic_elements(self, contig, ts):
        # compare information about genomic elements as recorded
        # by SLiM itself in metadata to what we think it should be
        mut_types = self.slim_metadata_key0(
            ts.metadata["SLiM"]["user_metadata"], "mutationTypes"
        )
        ge_types = self.slim_metadata_key0(
            ts.metadata["SLiM"]["user_metadata"], "genomicElementTypes"
        )
        self.verify_dfes_metadata(ts, ge_types)
        self.verify_discretized_dominance(contig, ts)
        assert len(contig.dme_list) == len(ge_types)
        for j, (dfe, intervals) in enumerate(
            zip(contig.dme_list, contig.interval_list)
        ):
            assert str(j) in ge_types
            ge = self.slim_metadata_key0(ge_types, str(j))
            # checking that the neutral mutations have 0.0 proportion unless
            # all the mutations are neutral in this dfe
            assert len(dfe.mutation_types) == len(dfe.proportions)
            ge_index = 0
            for mt, dfe_prop in zip(dfe.mutation_types, dfe.proportions):
                slim_prop = ge["mutationFractions"][ge_index]
                ge_index += 1
                if mt.is_neutral and not dfe.is_neutral:
                    assert slim_prop == 0.0
                else:
                    assert slim_prop == dfe_prop
                if mt.dominance_coeff_list is not None:
                    for _ in mt.dominance_coeff_list:
                        slim_prop = ge["mutationFractions"][ge_index]
                        assert slim_prop == 0.0
                        ge_index += 1
            assert ge_index == len(ge["mutationFractions"])
            # "+1" because SLiM's intervals are closed on both ends,
            # stdpopsim's are closed on the left, open on the right
            slim_intervals = np.column_stack(
                [
                    ge["intervalStarts"],
                    [x + 1 for x in ge["intervalEnds"]],
                ]
            )
            assert_array_equal(intervals, slim_intervals)
            ge_index = 0
            for mt in dfe.mutation_types:
                mt_id = ge["mutationTypes"][ge_index]
                ge_index += 1
                assert str(mt_id) in mut_types
                slim_mt = self.slim_metadata_key0(mut_types, str(mt_id))
                if mt.dominance_coeff_list is None:
                    assert mt.dominance_coeff == self.slim_metadata_key0(
                        self.slim_metadata_key0(slim_mt, "dominanceCoeff"), "fitnessT"
                    )
                else:
                    assert 0.5 == self.slim_metadata_key0(
                        self.slim_metadata_key0(slim_mt, "dominanceCoeff"), "fitnessT"
                    )
                    for h in mt.dominance_coeff_list:
                        mt_id = ge["mutationTypes"][ge_index]
                        ge_index += 1
                        assert str(mt_id) in mut_types
                        slim_mt = self.slim_metadata_key0(mut_types, str(mt_id))
                        assert np.allclose(
                            h,
                            self.slim_metadata_key0(
                                self.slim_metadata_key0(slim_mt, "dominanceCoeff"),
                                "fitnessT",
                            ),
                        )
                assert mt.distribution_type == self.slim_metadata_key0(
                    self.slim_metadata_key0(slim_mt, "distributionType"), "fitnessT"
                )
                assert len(mt.distribution_args) == len(
                    slim_mt["distributionParams"][0]["fitnessT"]
                )
                for a, b in zip(
                    mt.distribution_args, slim_mt["distributionParams"][0]["fitnessT"]
                ):
                    assert a == b
            assert ge_index == len(ge["mutationTypes"])

    def test_no_dfe(self):
        contig = get_test_contig()
        contig.clear_dmes()
        assert len(contig.dme_list) == 0
        engine = stdpopsim.get_engine("slim")
        with pytest.raises(ValueError):
            _ = engine.simulate(
                demographic_model=self.model,
                contig=contig,
                samples=self.samples,
            )

    def test_default_dfe(self):
        contig = get_test_contig()
        assert len(contig.dme_list) == 1
        engine = stdpopsim.get_engine("slim")
        ts = engine.simulate(
            demographic_model=self.model,
            contig=contig,
            samples=self.samples,
            verbosity=3,  # to get metadata output
            seed=135,
        )
        self.verify_genomic_elements(contig, ts)
        self.verify_mutation_rates(contig, ts)

    def test_multiple_dfes(self):
        contig = get_test_contig()
        L = contig.length
        example_dfes = self.get_example_dfes()
        for j, dfe in enumerate(example_dfes):
            contig.add_dme(
                np.array([[10 * (j + 1), 100 * (10 - j)], [L / 2, L]], dtype="int"), dfe
            )
        assert len(contig.dme_list) == 1 + len(example_dfes)
        engine = stdpopsim.get_engine("slim")
        ts = engine.simulate(
            demographic_model=self.model,
            contig=contig,
            samples=self.samples,
            verbosity=3,  # to get metadata output
            seed=246,
        )
        self.verify_genomic_elements(contig, ts)
        self.verify_mutation_rates(contig, ts)

    def test_unused_dfe(self):
        # test that even if a DFE ends up being unused then it'll still be there
        contig = get_test_contig()
        example_dfes = self.get_example_dfes()
        contig.add_dme(np.array([[0, contig.length]], dtype="int"), example_dfes[0])
        contig.add_dme(np.array([[0, contig.length]], dtype="int"), example_dfes[3])
        assert len(contig.dme_list) == 3
        engine = stdpopsim.get_engine("slim")
        ts = engine.simulate(
            demographic_model=self.model,
            contig=contig,
            samples=self.samples,
            verbosity=3,  # to get metadata output
            seed=357,
        )
        self.verify_genomic_elements(contig, ts)
        self.verify_mutation_rates(contig, ts)

    def test_same_dfes(self):
        # test that we can add multiple DFEs with the same name
        # (maybe the same, maybe not)
        contig = get_test_contig()
        L = int(contig.length)
        dfe0 = stdpopsim.DFE(
            id="dfe",
            description="the first one",
            long_description="hello world",
            proportions=[1.0],
            mutation_types=[self.example_mut_types[5][1]],
        )
        dfe1 = stdpopsim.DFE(
            id="dfe",
            description="the second one",
            long_description="I'm different but have the same name! =( =(",
            proportions=[0.2, 0.8],
            mutation_types=[m for _, m in self.example_mut_types[7:9]],
        )
        contig.add_dme(np.array([[0, 0.5 * L]], dtype="int"), dfe0)
        contig.add_dme(np.array([[0.2 * L, 0.4 * L]], dtype="int"), dfe0)
        contig.add_dme(np.array([[0.45 * L, L]], dtype="int"), dfe1)
        contig.add_dme(np.array([[0.7 * L, 0.9 * L]], dtype="int"), dfe0)
        assert len(contig.dme_list) == 5
        engine = stdpopsim.get_engine("slim")
        ts = engine.simulate(
            demographic_model=self.model,
            contig=contig,
            samples=self.samples,
            verbosity=3,  # to get metadata output
            seed=468,
        )
        self.verify_genomic_elements(contig, ts)
        self.verify_mutation_rates(contig, ts)

    @pytest.mark.filterwarnings("ignore::stdpopsim.SLiMScalingFactorWarning")
    def test_slim_produces_mutations(self):
        engine = stdpopsim.get_engine("slim")
        contig = get_test_contig()
        dfe = stdpopsim.DFE(
            id="test",
            description="non-neutral",
            long_description="",
            mutation_types=[
                stdpopsim.MutationType(),
                stdpopsim.MutationType(
                    distribution_type="lp", distribution_args=[0.01, 0.2]
                ),
            ],
            proportions=[0.5, 0.5],
        )
        contig.add_dme(np.array([[0, contig.length]], dtype="int"), dfe)
        ts = engine.simulate(
            demographic_model=self.model,
            contig=contig,
            samples=self.samples,
            slim_scaling_factor=10,
            slim_burn_in=0.1,
            verbosity=3,  # to get metadata output
            seed=579,
            _recap_and_rescale=False,
        )
        assert ts.num_sites > 0

    @pytest.mark.filterwarnings("ignore::stdpopsim.SLiMScalingFactorWarning")
    def test_no_neutral_mutations_are_simulated_by_slim(self):
        engine = stdpopsim.get_engine("slim")
        contig = get_test_contig()
        contig.mutation_rate = 10 * contig.mutation_rate
        ts = engine.simulate(
            demographic_model=self.model,
            contig=contig,
            samples=self.samples,
            slim_scaling_factor=10,
            slim_burn_in=0.1,
            verbosity=3,
            seed=147,
            _recap_and_rescale=False,
        )
        assert ts.num_sites == 0
        self.verify_genomic_elements(contig, ts)
        self.verify_mutation_rates(contig, ts)
        assert len(ts.metadata["stdpopsim"]["DFEs"]) == len(contig.dme_list)

        contig.dme_list[0].mutation_types = [
            stdpopsim.MutationType() for i in range(10)
        ]
        contig.dme_list[0].proportions = [1 / 10 for i in range(10)]
        ts = engine.simulate(
            demographic_model=self.model,
            contig=contig,
            samples=self.samples,
            slim_scaling_factor=10,
            slim_burn_in=0.1,
            verbosity=3,
            seed=258,
            _recap_and_rescale=False,
        )
        assert ts.num_sites == 0
        self.verify_genomic_elements(contig, ts)
        self.verify_mutation_rates(contig, ts)

    @pytest.mark.filterwarnings("ignore::stdpopsim.SLiMScalingFactorWarning")
    def test_neutral_dfe_slim_proportions(self):
        engine = stdpopsim.get_engine("slim")
        contig = get_test_contig()
        Q = 10
        ts = engine.simulate(
            demographic_model=self.model,
            contig=contig,
            samples=self.samples,
            slim_scaling_factor=Q,
            slim_burn_in=0.1,
            verbosity=3,
            seed=369,
            _recap_and_rescale=False,
        )
        ge_types = self.slim_metadata_key0(
            ts.metadata["SLiM"]["user_metadata"], "genomicElementTypes"
        )
        assert np.allclose(ge_types["0"][0]["mutationFractions"], [1.0])
        assert np.allclose(
            ts.metadata["SLiM"]["user_metadata"]["mutationRates"][0]["rates"], [0.0 * Q]
        )
        contig.add_dme(
            intervals=np.array([[0, contig.length]], dtype="int"),
            DME=stdpopsim.DFE(
                id="neutral_sel",
                description="neutral with some selected",
                long_description="test",
                mutation_types=[
                    stdpopsim.MutationType(),
                    stdpopsim.MutationType(
                        distribution_type="e",
                        distribution_args=[-0.01],
                    ),
                ],
                proportions=[0.9, 0.1],
            ),
        )
        ts = engine.simulate(
            demographic_model=self.model,
            contig=contig,
            samples=self.samples,
            slim_scaling_factor=Q,
            slim_burn_in=0.1,
            verbosity=3,
            seed=470,
            _recap_and_rescale=False,
        )
        ge_types = self.slim_metadata_key0(
            ts.metadata["SLiM"]["user_metadata"], "genomicElementTypes"
        )
        assert np.allclose(ge_types["1"][0]["mutationFractions"], [0.0, 0.1])
        assert np.allclose(
            ts.metadata["SLiM"]["user_metadata"]["mutationRates"][0]["rates"],
            [contig.mutation_rate * 0.1 * Q],
        )

    def test_warn_when_dfe_intervals_outside_contig(self):
        contig = get_test_contig()
        dfe = stdpopsim.DFE(
            id="test",
            description="non-neutral",
            long_description="",
            mutation_types=[
                stdpopsim.MutationType(),
                stdpopsim.MutationType(
                    distribution_type="lp", distribution_args=[0.01, 0.2]
                ),
            ],
            proportions=[0.5, 0.5],
        )
        with pytest.warns(UserWarning, match="No intervals remain"):
            contig.add_dme(np.array([[1e6, 1.1e6]], dtype="int"), dfe)
        assert contig.interval_list[1].shape[0] == 0

    def test_chromosomal_segment(self):
        left = 100101
        right = 201024
        species = stdpopsim.get_species("HomSap")
        contig = species.get_contig("chr22", left=left, right=right)
        L = contig.length
        example_dfes = self.get_example_dfes()
        for j, dfe in enumerate(example_dfes):
            contig.add_dme(
                left
                + np.array([[10 * (j + 1), 100 * (10 - j)], [L / 2, L]], dtype="int"),
                dfe,
            )
        assert len(contig.dme_list) == 1 + len(example_dfes)
        engine = stdpopsim.get_engine("slim")
        ts = engine.simulate(
            demographic_model=self.model,
            contig=contig,
            samples=self.samples,
            verbosity=3,  # to get metadata output
            seed=159,
        )
        self.verify_genomic_elements(contig, ts)
        self.verify_mutation_rates(contig, ts)
        assert int(ts.sequence_length) == contig.length

    def test_dfe_clipping_to_segment(self):
        left = 100101
        right = 201024
        homsap = stdpopsim.get_species("HomSap")

        # check that default DFE is clipped to [left, right]
        contig = homsap.get_contig("chr22", left=left, right=right)
        dfe_breaks, dfe_type = contig.dme_breakpoints()
        assert dfe_breaks.size == 4 and dfe_type.size == 3
        assert dfe_breaks[1] == left and dfe_breaks[2] == right
        assert dfe_type[0] == dfe_type[2] == -1 and dfe_type[1] == 0

        # check that added DFE is clipped to [left, right]
        dfe = homsap.get_dfe("Gamma_K17")
        contig.add_dme(np.array([[0, contig.length]], dtype="int"), dfe)
        dfe_breaks, dfe_type = contig.dme_breakpoints()
        assert dfe_breaks.size == 4 and dfe_type.size == 3
        assert dfe_breaks[1] == left and dfe_breaks[2] == right
        assert dfe_type[0] == dfe_type[2] == -1 and dfe_type[1] == 1

        # check that (not recapitated) simulation has no recombinations or mutations
        # in the "missing" flanks
        engine = stdpopsim.get_engine("slim")
        demogr = stdpopsim.PiecewiseConstantSize(1e3)
        ts = engine.simulate(
            demographic_model=demogr,
            contig=contig,
            samples={"pop_0": 10},
            seed=1234,
            _recap_and_rescale=False,
        )
        assert ts.first().interval.right >= left
        assert ts.last().interval.left <= right
        mutations_in_region = np.logical_and(
            ts.sites_position[ts.mutations_site] >= left,
            ts.sites_position[ts.mutations_site] <= right,
        )
        assert np.all(mutations_in_region)

    def test_dominance_coeff_list(self):
        # test that discretized h-s relationships work
        contig = get_test_contig()
        L = int(contig.length)
        emts = [emt for _, emt in self.example_mut_types[10:12]]
        for emt in emts:
            assert emt.dominance_coeff_list is not None
        dfe0 = stdpopsim.DFE(
            id="dfe",
            description="the first one",
            long_description="hello world",
            proportions=[1.0, 0.0],
            mutation_types=emts,
        )
        emts = [emt for _, emt in self.example_mut_types[12:15]]
        for emt in emts:
            assert emt.dominance_coeff_list is not None
        dfe1 = stdpopsim.DFE(
            id="dfe",
            description="the second one",
            long_description="I'm different but have the same name! =( =(",
            proportions=[0.2, 0.7, 0.1],
            mutation_types=emts,
        )
        contig.add_dme(np.array([[0, 0.5 * L]], dtype="int"), dfe0)
        contig.add_dme(np.array([[0.2 * L, 0.4 * L]], dtype="int"), dfe0)
        contig.add_dme(np.array([[0.45 * L, L]], dtype="int"), dfe1)
        contig.add_dme(np.array([[0.7 * L, 0.9 * L]], dtype="int"), dfe0)
        assert len(contig.dme_list) == 5
        engine = stdpopsim.get_engine("slim")
        contig.mutation_rate *= 10
        ts = engine.simulate(
            demographic_model=self.model,
            contig=contig,
            samples=self.samples,
            verbosity=3,  # to get metadata output
            seed=260,
        )
        assert len(ts.metadata["stdpopsim"]["DFEs"]) == len(contig.dme_list) + 1
        # slim mutation type IDs with dominance coeff lists:
        mut_id_haslist = {}
        for dfe in ts.metadata["stdpopsim"]["DFEs"]:
            for mt in dfe["mutation_types"]:
                haslist = (
                    "dominance_coeff_list" in mt
                    and mt["dominance_coeff_list"] is not None
                )
                for slim_id in mt["slim_mutation_type_id"]:
                    assert slim_id not in mut_id_haslist
                    mut_id_haslist[slim_id] = haslist
        num_target_muts = 0
        mut_metadata = pyslim.mutation_metadata(ts)
        for mut in ts.mutations():
            for slim_idx in mut.metadata["slim_ids"]:
                md = mut_metadata[slim_idx]
                if mut_id_haslist[md["mutation_type"]]:
                    num_target_muts += 1
        # the number 20 is not important, just want to make sure we have *some*
        assert num_target_muts > 20
        self.verify_genomic_elements(contig, ts)
        self.verify_mutation_rates(contig, ts)


class TestLogfile(PiecewiseConstantSizeMixin):
    # tmp_path is a pytest fixture
    def test_logfile(self, tmp_path):
        engine = stdpopsim.get_engine("slim")
        logfile = tmp_path / "slim.log"
        _ = engine.simulate(
            demographic_model=self.model,
            contig=self.contig,
            samples=self.samples,
            slim_burn_in=0.1,
            logfile=logfile,
        )
        with open(logfile, "r") as f:
            header = f.readline().strip().split(",")
            data = np.loadtxt(f, delimiter=",")
        assert header[0] == "tick"
        assert header[1][:8] == "fitness_"
        assert header[2][:8] == "fitness_"
        # neutral model, should have no fitness variation
        assert np.all(data[:, 1] == 1.0)
        assert np.all(data[:, 2] == 0.0)


class TestDrawMutation(PiecewiseConstantSizeMixin):
    def test_draw_mutation(self):
        contig = get_test_contig()
        contig.add_single_site(id=self.mut_id, coordinate=100)
        extended_events = [
            stdpopsim.DrawMutation(
                time=self.T_mut,
                single_site_id=self.mut_id,
                population="pop_0",
            ),
        ]
        engine = stdpopsim.get_engine("slim")
        engine.simulate(
            demographic_model=self.model,
            contig=contig,
            samples=self.samples,
            extended_events=extended_events,
            dry_run=True,
        )

    def test_draw_mutations_at_different_sites(self):
        contig = get_test_contig()
        contig.add_single_site(id="recent", coordinate=100)
        contig.add_single_site(id="older", coordinate=101)
        extended_events = [
            stdpopsim.DrawMutation(
                time=self.T_mut // 2,
                single_site_id="recent",
                population="pop_0",
            ),
            stdpopsim.DrawMutation(
                time=self.T_mut,
                single_site_id="older",
                population="pop_0",
            ),
        ]
        engine = stdpopsim.get_engine("slim")
        engine.simulate(
            demographic_model=self.model,
            contig=contig,
            samples=self.samples,
            extended_events=extended_events,
            dry_run=True,
        )

    def test_draw_multiple_mutations_at_same_site(self):
        contig = get_test_contig()
        contig.add_single_site(id="mutant", coordinate=100)
        extended_events = [
            stdpopsim.DrawMutation(
                time=self.T_mut // 2,
                single_site_id="mutant",
                population="pop_0",
            ),
            stdpopsim.DrawMutation(
                time=self.T_mut,
                single_site_id="mutant",
                population="pop_0",
            ),
        ]
        engine = stdpopsim.get_engine("slim")
        with pytest.raises(ValueError, match="maximum of one mutation is allowed"):
            engine.simulate(
                demographic_model=self.model,
                contig=contig,
                samples=self.samples,
                extended_events=extended_events,
                dry_run=True,
            )

    def test_invalid_single_site_id(self):
        engine = stdpopsim.get_engine("slim")
        for single_site_id in ["deleterious", "sweep"]:
            extended_events = [
                stdpopsim.DrawMutation(
                    time=self.T_mut,
                    single_site_id=single_site_id,
                    population="pop_0",
                ),
            ]
            with pytest.raises(ValueError, match="must exist and be uniquely labelled"):
                engine.simulate(
                    demographic_model=self.model,
                    contig=self.contig,
                    samples=self.samples,
                    extended_events=extended_events,
                    dry_run=True,
                )

    def test_no_mutation_types_defined(self):
        extended_events = [
            stdpopsim.DrawMutation(
                time=self.T_mut,
                single_site_id=self.mut_id,
                population="pop_0",
            ),
        ]
        contig = get_test_contig()
        contig.add_single_site(id=self.mut_id, coordinate=100)
        contig.dme_list[1].mutation_types = []
        engine = stdpopsim.get_engine("slim")
        with pytest.raises(ValueError, match="must contain a single mutation type"):
            engine.simulate(
                demographic_model=self.model,
                contig=contig,
                samples=self.samples,
                extended_events=extended_events,
                dry_run=True,
            )

    def test_multiple_mutation_types_defined(self):
        extended_events = [
            stdpopsim.DrawMutation(
                time=self.T_mut,
                single_site_id="test",
                population="pop_0",
            ),
        ]
        contig = get_test_contig()
        mt = stdpopsim.MutationType(
            distribution_type="f",
            dominance_coeff=1.0,
            distribution_args=[0.0],
            convert_to_substitution=False,
        )
        dfe = stdpopsim.DFE(
            id="test",
            mutation_types=[mt, mt],
            proportions=[0.5, 0.5],
            description="test test",
            long_description="test test test",
        )
        contig.add_dme(
            intervals=np.array([[100, 101]], dtype="int"),
            DME=dfe,
        )
        engine = stdpopsim.get_engine("slim")
        with pytest.raises(ValueError, match="must contain a single mutation type"):
            engine.simulate(
                demographic_model=self.model,
                contig=contig,
                samples=self.samples,
                extended_events=extended_events,
                dry_run=True,
            )

    def test_fitness_distribution_not_fixed(self):
        extended_events = [
            stdpopsim.DrawMutation(
                time=self.T_mut,
                single_site_id="test",
                population="pop_0",
            ),
        ]
        contig = get_test_contig()
        contig.add_single_site(id="test", coordinate=100)
        mt = stdpopsim.MutationType(
            distribution_type="g",
            dominance_coeff=1.0,
            distribution_args=[1.0, 2.0],
            convert_to_substitution=False,
        )
        contig.dme_list[1].mutation_types[0] = mt
        engine = stdpopsim.get_engine("slim")
        with pytest.raises(ValueError, match="instead of a fixed fitness coefficient"):
            engine.simulate(
                demographic_model=self.model,
                contig=contig,
                samples=self.samples,
                extended_events=extended_events,
                dry_run=True,
            )

    def test_multiple_intervals(self):
        extended_events = [
            stdpopsim.DrawMutation(
                time=self.T_mut,
                single_site_id="test",
                population="pop_0",
            ),
        ]
        contig = get_test_contig()
        mt = stdpopsim.MutationType(
            distribution_type="f",
            dominance_coeff=1.0,
            distribution_args=[0.0],
            convert_to_substitution=False,
        )
        dfe = stdpopsim.DFE(
            id="test",
            mutation_types=[mt],
            proportions=[1.0],
            description="test test",
            long_description="test test test",
        )
        contig.add_dme(
            intervals=np.array([[100, 101], [103, 104]], dtype="int"),
            DME=dfe,
        )
        engine = stdpopsim.get_engine("slim")
        with pytest.raises(ValueError, match="refers to a DFE with intervals"):
            engine.simulate(
                demographic_model=self.model,
                contig=contig,
                samples=self.samples,
                extended_events=extended_events,
                dry_run=True,
            )

    def test_interval_too_large(self):
        extended_events = [
            stdpopsim.DrawMutation(
                time=self.T_mut,
                single_site_id="test",
                population="pop_0",
            ),
        ]
        contig = get_test_contig()
        mt = stdpopsim.MutationType(
            distribution_type="f",
            dominance_coeff=1.0,
            distribution_args=[0.0],
            convert_to_substitution=False,
        )
        dfe = stdpopsim.DFE(
            id="test",
            mutation_types=[mt],
            proportions=[1.0],
            description="test test",
            long_description="test test test",
        )
        contig.add_dme(
            intervals=np.array([[100, 102]], dtype="int"),
            DME=dfe,
        )
        engine = stdpopsim.get_engine("slim")
        with pytest.raises(ValueError, match="refers to a DFE with intervals"):
            engine.simulate(
                demographic_model=self.model,
                contig=contig,
                samples=self.samples,
                extended_events=extended_events,
                dry_run=True,
            )

    def test_duplicate_mutation_ids(self):
        extended_events = [
            stdpopsim.DrawMutation(
                time=self.T_mut,
                single_site_id="test",
                population="pop_0",
            ),
        ]
        contig = get_test_contig()
        contig.add_single_site(id="test", coordinate=100)
        contig.add_single_site(id="test", coordinate=110)
        engine = stdpopsim.get_engine("slim")
        with pytest.raises(ValueError, match="must exist and be uniquely labelled"):
            engine.simulate(
                demographic_model=self.model,
                contig=contig,
                samples=self.samples,
                extended_events=extended_events,
                dry_run=True,
            )

    def test_mutation_has_no_interval(self):
        extended_events = [
            stdpopsim.DrawMutation(
                time=self.T_mut,
                single_site_id="test",
                population="pop_0",
            ),
        ]
        contig = get_test_contig()
        contig.add_single_site(id="test", coordinate=100)
        contig.add_single_site(id="overlapping", coordinate=100)
        engine = stdpopsim.get_engine("slim")
        with pytest.raises(ValueError, match="has no coordinate"):
            engine.simulate(
                demographic_model=self.model,
                contig=contig,
                samples=self.samples,
                extended_events=extended_events,
                dry_run=True,
            )

    def test_bad_time(self):
        for time in (-1,):
            with pytest.raises(ValueError):
                stdpopsim.DrawMutation(
                    time=time,
                    single_site_id="irrelevant",
                    population="pop_0",
                )
        for time in (0, -1):
            with pytest.raises(ValueError):
                stdpopsim.DrawMutation(
                    time=stdpopsim.GenerationAfter(time),
                    single_site_id="irrelevant",
                    population="pop_0",
                )


class TestAlleleFrequencyConditioning(PiecewiseConstantSizeMixin):
    @pytest.mark.filterwarnings("ignore::stdpopsim.SLiMScalingFactorWarning")
    def test_drawn_mutation_not_lost(self):
        engine = stdpopsim.get_engine("slim")
        ct = get_test_contig()
        ct.mutation_rate = 0.0
        ct.add_single_site(id="test", coordinate=100)
        extended_events = [
            stdpopsim.DrawMutation(
                time=self.T_mut,
                single_site_id="test",
                population="pop_0",
            ),
            stdpopsim.ConditionOnAlleleFrequency(
                start_time=0,
                end_time=0,
                single_site_id="test",
                population="pop_0",
                op=">",
                allele_frequency=0,
            ),
        ]
        ts = engine.simulate(
            demographic_model=self.model,
            contig=ct,
            samples=self.samples,
            extended_events=extended_events,
            slim_scaling_factor=10,
            slim_burn_in=0.1,
            seed=321,
            _recap_and_rescale=False,
        )
        assert ts.num_mutations == 1

    @pytest.mark.filterwarnings("ignore::stdpopsim.SLiMScalingFactorWarning")
    def test_drawn_mutation_is_lost(self):
        engine = stdpopsim.get_engine("slim")
        ct = get_test_contig()
        ct.mutation_rate = 0.0
        ct.add_single_site(id="test", coordinate=100)
        extended_events = [
            stdpopsim.DrawMutation(
                time=self.T_mut,
                single_site_id="test",
                population="pop_0",
            ),
            stdpopsim.ConditionOnAlleleFrequency(
                start_time=0,
                end_time=0,
                single_site_id="test",
                population="pop_0",
                op="<=",
                allele_frequency=0,
            ),
        ]
        ts = engine.simulate(
            demographic_model=self.model,
            contig=ct,
            samples=self.samples,
            extended_events=extended_events,
            slim_scaling_factor=10,
            slim_burn_in=0.1,
            seed=432,
            _recap_and_rescale=False,
        )
        assert ts.num_mutations == 0

    @pytest.mark.filterwarnings("ignore::stdpopsim.SLiMScalingFactorWarning")
    def test_drawn_mutation_meets_AF_threshold(self):
        engine = stdpopsim.get_engine("slim")
        ct = get_test_contig()
        ct.mutation_rate = 0.0
        ct.add_single_site(id="test", coordinate=100)
        for af_threshold, seed in zip((0.01, 0.1, 0.2), (1, 2, 3)):
            extended_events = [
                stdpopsim.DrawMutation(
                    time=self.T_mut,
                    single_site_id="test",
                    population="pop_0",
                ),
                # Condition on desired AF at end of simulation.
                stdpopsim.ConditionOnAlleleFrequency(
                    start_time=0,
                    end_time=0,
                    single_site_id="test",
                    population="pop_0",
                    op=">=",
                    allele_frequency=af_threshold,
                ),
            ]
            ts = engine.simulate(
                demographic_model=self.model,
                contig=ct,
                samples=self.samples,
                extended_events=extended_events,
                slim_scaling_factor=10,
                slim_burn_in=0.1,
                seed=seed,
                _recap_and_rescale=False,
            )
            assert ts.num_mutations == 1
            assert self.allele_frequency(ts) >= af_threshold

    def test_bad_AF_conditioning_parameters(self):
        for op, af in [
            # bad ops
            ("=", 0.5),
            ("==", 0.5),
            ("!=", 0.5),
            ({}, 0.5),
            ("", 0.5),
            # bad allele frequencies
            ("<", -1),
            ("<=", 2.0),
            # condition is always false
            ("<", 0),
            (">", 1),
            # condition is always true
            (">=", 0),
            ("<=", 1),
        ]:
            with pytest.raises(ValueError):
                stdpopsim.ConditionOnAlleleFrequency(
                    start_time=0,
                    end_time=0,
                    single_site_id="irrelevant",
                    population="pop_0",
                    op=op,
                    allele_frequency=af,
                )

    def test_bad_times(self):
        for start_time, end_time in [(-1, 0), (0, -1), (1, 100)]:
            with pytest.raises(ValueError):
                stdpopsim.ConditionOnAlleleFrequency(
                    start_time=start_time,
                    end_time=end_time,
                    single_site_id="irrelevant",
                    population="pop_0",
                    op=">",
                    allele_frequency=0,
                )

    def test_bad_GenerationAfter_times(self):
        engine = stdpopsim.get_engine("slim")
        for start_time, end_time in [
            # Errors caught when the event is created.
            (-1, 0),
            (0, -1),
            (1, 100),
            (100, 100),
            (0, 0),
            # Errors caught when the GenerationAfter has been calculated.
            (1e-9, 0),
            (100 + 1e-9, 100),
        ]:
            with pytest.raises(ValueError):
                extended_events = [
                    stdpopsim.DrawMutation(
                        time=self.T_mut,
                        single_site_id=self.mut_id,
                        population="pop_0",
                    ),
                    stdpopsim.ConditionOnAlleleFrequency(
                        start_time=stdpopsim.GenerationAfter(start_time),
                        end_time=end_time,
                        single_site_id=self.mut_id,
                        population="pop_0",
                        op=">",
                        allele_frequency=0,
                    ),
                ]
                engine.simulate(
                    demographic_model=self.model,
                    contig=self.contig,
                    samples=self.samples,
                    extended_events=extended_events,
                    dry_run=True,
                )

    def test_op_id(self):
        op_types = stdpopsim.ConditionOnAlleleFrequency.op_types
        for op in op_types:
            id = stdpopsim.ConditionOnAlleleFrequency.op_id(op)
            assert 0 <= id < len(op_types)
        for op in ("==", "=", "!=", {}, ""):
            with pytest.raises(ValueError):
                id = stdpopsim.ConditionOnAlleleFrequency.op_id(op)

    def test_no_drawn_mutation(self):
        extended_events = [
            stdpopsim.ConditionOnAlleleFrequency(
                start_time=stdpopsim.GenerationAfter(self.T_mut),
                end_time=0,
                single_site_id=self.mut_id,
                population="pop_0",
                op=">",
                allele_frequency=0,
            ),
        ]
        engine = stdpopsim.get_engine("slim")
        with pytest.raises(ValueError, match="no mutation is drawn at this site"):
            engine.simulate(
                demographic_model=self.model,
                contig=self.contig,
                samples=self.samples,
                extended_events=extended_events,
                dry_run=True,
            )


class TestChangeMutationFitness(PiecewiseConstantSizeMixin):
    # Testing stdpopsim.ChangeMutationFitness is challenging, because
    # the side-effects are not deterministic. But if we condition on fixation
    # of a drawn mutation, such a simulation will be very slow without strong
    # positive selection (because we effectively do rejection sampling on the
    # simulation until we get one that meets the allele frequency condition).
    # So if this test takes more than a few seconds to run, that's a good
    # indication that selection is not acting.
    @pytest.mark.filterwarnings("ignore::stdpopsim.SLiMScalingFactorWarning")
    def test_positive_mutation_meets_AF_threshold(self):
        engine = stdpopsim.get_engine("slim")
        for af_threshold, seed in zip((0.5, 1), (1, 2)):
            extended_events = [
                stdpopsim.DrawMutation(
                    time=self.T_mut,
                    single_site_id=self.mut_id,
                    population="pop_0",
                ),
                stdpopsim.ChangeMutationFitness(
                    start_time=stdpopsim.GenerationAfter(self.T_mut),
                    end_time=0,
                    single_site_id=self.mut_id,
                    population="pop_0",
                    selection_coeff=0.1,
                    dominance_coeff=0.5,
                ),
                # Condition on AF > 0, to restore() immediately if the
                # allele is lost.
                stdpopsim.ConditionOnAlleleFrequency(
                    start_time=stdpopsim.GenerationAfter(self.T_mut),
                    end_time=0,
                    single_site_id=self.mut_id,
                    population="pop_0",
                    op=">",
                    allele_frequency=0,
                ),
                # Condition on desired AF at end of simulation.
                stdpopsim.ConditionOnAlleleFrequency(
                    start_time=0,
                    end_time=0,
                    single_site_id=self.mut_id,
                    population="pop_0",
                    op=">=",
                    allele_frequency=af_threshold,
                ),
            ]
            ts = engine.simulate(
                demographic_model=self.model,
                contig=self.contig,
                samples=self.samples,
                extended_events=extended_events,
                slim_scaling_factor=10,
                slim_burn_in=0.1,
                seed=seed,
                _recap_and_rescale=False,
            )
            assert ts.num_mutations == 1
            assert self.allele_frequency(ts) >= af_threshold

    @pytest.mark.filterwarnings("ignore::stdpopsim.SLiMScalingFactorWarning")
    def test_referenced_single_site_is_nonneutral(self):
        engine = stdpopsim.get_engine("slim")
        contig = get_test_contig()
        contig.add_single_site("one", coordinate=100)
        contig.add_single_site("two", coordinate=101)
        extended_events = [
            stdpopsim.DrawMutation(
                time=self.T_mut,
                single_site_id="one",
                population="pop_0",
            ),
        ]
        ts = engine.simulate(
            demographic_model=self.model,
            contig=contig,
            samples=self.samples,
            extended_events=extended_events,
            seed=543,
        )
        referenced_dfe = ts.metadata["stdpopsim"]["DFEs"][1]
        assert referenced_dfe["id"] == "one"
        assert referenced_dfe["mutation_types"][0]["is_neutral"] is False
        unreferenced_dfe = ts.metadata["stdpopsim"]["DFEs"][2]
        assert unreferenced_dfe["id"] == "two"
        assert unreferenced_dfe["mutation_types"][0]["is_neutral"] is True

    def test_no_drawn_mutation(self):
        extended_events = [
            stdpopsim.ChangeMutationFitness(
                start_time=stdpopsim.GenerationAfter(self.T_mut),
                end_time=0,
                single_site_id=self.mut_id,
                selection_coeff=0.1,
                dominance_coeff=0.5,
            ),
        ]
        engine = stdpopsim.get_engine("slim")
        with pytest.raises(ValueError, match="no mutation is drawn at this site"):
            engine.simulate(
                demographic_model=self.model,
                contig=self.contig,
                samples=self.samples,
                extended_events=extended_events,
                dry_run=True,
            )

    def test_bad_times(self):
        for start_time, end_time in [(-1, 0), (0, -1), (1, 100)]:
            with pytest.raises(ValueError):
                stdpopsim.ChangeMutationFitness(
                    start_time=start_time,
                    end_time=end_time,
                    single_site_id="irrelevant",
                    population="pop_0",
                    selection_coeff=0.1,
                    dominance_coeff=0.5,
                )

    def test_population_name(self):
        engine = stdpopsim.get_engine("slim")
        for pop in ["not present", 0]:
            extended_events = [
                stdpopsim.ChangeMutationFitness(
                    start_time=stdpopsim.GenerationAfter(self.T_mut),
                    end_time=0,
                    single_site_id=self.mut_id,
                    population=pop,
                    selection_coeff=0.1,
                    dominance_coeff=0.5,
                ),
            ]
            with pytest.raises(ValueError, match="is not in demographic model"):
                engine.simulate(
                    demographic_model=self.model,
                    contig=self.contig,
                    samples=self.samples,
                    extended_events=extended_events,
                    dry_run=True,
                )

    def test_bad_GenerationAfter_times(self):
        engine = stdpopsim.get_engine("slim")
        for start_time, end_time in [
            # Errors caught when the event is created.
            (-1, 0),
            (0, -1),
            (1, 100),
            (100, 100),
            (0, 0),
            # Errors caught when the GenerationAfter has been calculated.
            (1e-9, 0),
            (100 + 1e-9, 100),
        ]:
            with pytest.raises(ValueError):
                extended_events = [
                    stdpopsim.DrawMutation(
                        time=self.T_mut,
                        single_site_id=self.mut_id,
                        population="pop_0",
                    ),
                    stdpopsim.ChangeMutationFitness(
                        start_time=stdpopsim.GenerationAfter(start_time),
                        end_time=end_time,
                        single_site_id=self.mut_id,
                        population="pop_0",
                        selection_coeff=0.1,
                        dominance_coeff=0.5,
                    ),
                ]
                engine.simulate(
                    demographic_model=self.model,
                    contig=self.contig,
                    samples=self.samples,
                    extended_events=extended_events,
                    dry_run=True,
                )


class TestExtendedEvents(PiecewiseConstantSizeMixin):
    def test_bad_extended_events(self):
        engine = stdpopsim.get_engine("slim")
        for bad_ee in [
            msprime.PopulationParametersChange(time=0, initial_size=100),
            None,
            {},
            "",
        ]:
            with pytest.raises(ValueError):
                engine.simulate(
                    demographic_model=self.model,
                    contig=self.contig,
                    samples=self.samples,
                    extended_events=[bad_ee],
                    dry_run=True,
                )


class TestSelectiveSweep(PiecewiseConstantSizeMixin):
    @staticmethod
    def _get_island_model(Ne=1000, migration_rate=0.01):
        model = msprime.Demography()
        model.add_population(initial_size=Ne, name="pop_0")
        model.add_population(initial_size=Ne, name="pop_1")
        model.set_migration_rate(source="pop_0", dest="pop_1", rate=migration_rate)
        model.set_migration_rate(source="pop_1", dest="pop_0", rate=migration_rate)
        return stdpopsim.DemographicModel(
            id="🏝️",
            description="island model",
            long_description="for sweep tests",
            model=model,
            generation_time=1,
        )

    @staticmethod
    def _fitness_per_generation(
        logfile, start_generation_ago, end_generation_ago, pop=0
    ):
        # NB: Be careful of rounding error in log with weak selection
        assert start_generation_ago >= end_generation_ago

        # Pull out average fitness for every generation in a specified time
        # interval from the fitness logfile. Columns are:
        #   "tick", "fitness_p0_mean", "fitness_p0_sd"
        # This test will break if the logfile format changes.
        log = np.genfromtxt(logfile, delimiter=",", names=True)
        tick = log["tick"].astype(int)

        # Because of save-restore during rejection sampling, the log may
        # contain multiple trajectories; keep the one that passed (last
        # fitness value for a given generation).
        accepted_trajectory = {
            i: x for i, x in zip(tick, log["fitness_p" + str(pop) + "_mean"])
        }
        generation = np.array(sorted(accepted_trajectory))
        mean_fitness = np.array([accepted_trajectory[i] for i in generation])
        generation = np.max(generation) - generation

        # Generations in which trajectory was rejected
        rejected = [tick[i + 1] <= tick[i] for i in range(len(tick) - 1)] + [False]
        rejections_by_generation = collections.Counter(np.max(tick) - tick[rejected])

        # Check that logging interval hits sweep boundaries exactly.  Fitness
        # is calculated in the early() block; so in the logfile, mean fitness
        # refers to the fitness of the generation **previous** to the tick.
        start_generation_ago = max(start_generation_ago - 1, 0)
        end_generation_ago = max(end_generation_ago - 1, 0)
        in_sweep = np.logical_and(
            generation <= start_generation_ago,
            generation >= end_generation_ago,
        )
        assert np.max(generation[in_sweep]) == start_generation_ago
        assert np.min(generation[in_sweep]) == end_generation_ago
        assert np.sum(in_sweep) == start_generation_ago - end_generation_ago + 1

        return (
            mean_fitness[in_sweep],
            mean_fitness[~in_sweep],
            rejections_by_generation,
        )

    @pytest.mark.usefixtures("tmp_path")
    def test_sweep(self, tmp_path):
        mutation_generation_ago = 1000
        for start_generation_ago in [
            mutation_generation_ago // 2,
            mutation_generation_ago,
        ]:
            for end_generation_ago in [0, mutation_generation_ago // 4]:
                logfile = tmp_path / "sweep.logfile"
                engine = stdpopsim.get_engine("slim")
                contig = get_test_contig()
                locus_id = "sweep"
                contig.add_single_site(
                    id=locus_id,
                    coordinate=100,
                )
                extended_events = stdpopsim.selective_sweep(
                    single_site_id=locus_id,
                    population="pop_0",
                    mutation_generation_ago=mutation_generation_ago,
                    start_generation_ago=start_generation_ago,
                    end_generation_ago=end_generation_ago,
                    selection_coeff=0.1,
                )
                engine.simulate(
                    demographic_model=self.model,
                    contig=contig,
                    samples=self.samples,
                    extended_events=extended_events,
                    slim_burn_in=1,
                    logfile=logfile,
                    logfile_interval=1,
                    seed=654,
                )
                in_sweep, outside_sweep, _ = self._fitness_per_generation(
                    logfile=logfile,
                    start_generation_ago=start_generation_ago,
                    end_generation_ago=end_generation_ago,
                    pop=0,
                )
                assert np.all(in_sweep > 1)
                assert np.all(outside_sweep == 1)

    @pytest.mark.usefixtures("tmp_path")
    def test_sweep_meets_min_freq_at_start(self, tmp_path):
        mutation_generation_ago = 10
        start_generation_ago = 8
        s = 0.01
        # condition on a difficult-to-reach frequency, i.e.
        min_freq = 3 * (mutation_generation_ago - start_generation_ago) / (2 * self.N0)
        logfile = tmp_path / "sweep_start_af.logfile"
        engine = stdpopsim.get_engine("slim")
        contig = get_test_contig()
        locus_id = "sweep"
        contig.add_single_site(
            id=locus_id,
            coordinate=100,
        )
        extended_events = stdpopsim.selective_sweep(
            single_site_id=locus_id,
            population="pop_0",
            mutation_generation_ago=mutation_generation_ago,
            start_generation_ago=start_generation_ago,
            min_freq_at_start=min_freq,
            selection_coeff=s,
            dominance_coeff=0.5,
        )
        idx = 0
        while idx < 100:
            engine.simulate(
                demographic_model=self.model,
                contig=contig,
                samples=self.samples,
                extended_events=extended_events,
                slim_burn_in=1,
                logfile=logfile,
                logfile_interval=1,
                seed=654 + idx,  # otherwise we just repeat the same simulation?
            )
            in_sweep, outside_sweep, rejections = self._fitness_per_generation(
                logfile=logfile,
                start_generation_ago=start_generation_ago,
                end_generation_ago=0,
                pop=0,
            )
            # ensure that rejections are occuring in the generation of the AF
            # condition
            print(rejections)
            if start_generation_ago in rejections.keys():
                break
            idx += 1
        assert idx < 100
        assert np.all(outside_sweep == 1.0)
        assert in_sweep[0] >= 1 + s * min_freq * (1 - 1e-5)

    @pytest.mark.usefixtures("tmp_path")
    def test_sweep_meets_min_freq_at_end(self, tmp_path):
        mutation_generation_ago = 10
        end_generation_ago = 8
        s = 0.01
        # condition on a difficult-to-reach frequency, i.e.
        min_freq = 3 * (mutation_generation_ago - end_generation_ago) / (2 * self.N0)
        logfile = tmp_path / "sweep_end_af.logfile"
        engine = stdpopsim.get_engine("slim")
        contig = get_test_contig()
        locus_id = "sweep"
        contig.add_single_site(
            id=locus_id,
            coordinate=100,
        )
        extended_events = stdpopsim.selective_sweep(
            single_site_id=locus_id,
            population="pop_0",
            mutation_generation_ago=mutation_generation_ago,
            end_generation_ago=end_generation_ago,
            min_freq_at_end=min_freq,
            selection_coeff=s,
            dominance_coeff=0.5,
        )
        idx = 0
        while idx < 100:
            engine.simulate(
                demographic_model=self.model,
                contig=contig,
                samples=self.samples,
                extended_events=extended_events,
                slim_burn_in=1,
                logfile=logfile,
                logfile_interval=1,
                seed=765 + idx,
            )
            in_sweep, outside_sweep, rejections = self._fitness_per_generation(
                logfile=logfile,
                start_generation_ago=mutation_generation_ago,
                end_generation_ago=end_generation_ago,
                pop=0,
            )
            # ensure that rejections are occuring in the generation of the AF
            # condition
            if end_generation_ago in rejections.keys():
                break
            idx += 1
        assert np.all(outside_sweep == 1.0)
        assert in_sweep[-1] >= 1 + s * min_freq * (1 - 1e-5)

    def test_sweep_with_negative_selection_coeff(self):
        with pytest.raises(ValueError, match="coefficient must be"):
            stdpopsim.selective_sweep(
                single_site_id="irrelevant",
                population="irrelevant",
                mutation_generation_ago=1000,
                selection_coeff=-0.1,
            )

    def test_sweep_with_bad_AF_conditions(self):
        for start_freq, end_freq in zip([-0.1, 0.1], [0.1, -0.1]):
            with pytest.raises(ValueError, match="of the sweep must be in"):
                stdpopsim.selective_sweep(
                    single_site_id="irrelevant",
                    population="irrelevant",
                    mutation_generation_ago=1000,
                    selection_coeff=0.1,
                    start_generation_ago=100,
                    min_freq_at_start=start_freq,
                    min_freq_at_end=end_freq,
                )
        with pytest.raises(
            ValueError, match="coincides with the introduction of the mutation"
        ):
            stdpopsim.selective_sweep(
                single_site_id="irrelevant",
                population="irrelevant",
                mutation_generation_ago=1000,
                start_generation_ago=1000,
                selection_coeff=0.1,
                min_freq_at_start=0.1,
            )

    @pytest.mark.usefixtures("tmp_path")
    def test_global_sweep(self, tmp_path):
        mutation_generation_ago = 100
        start_generation_ago = 50
        end_generation_ago = 30
        logfile = tmp_path / "sweep_not_restricted.logfile"
        engine = stdpopsim.get_engine("slim")
        model = self._get_island_model()
        contig = get_test_contig()
        locus_id = "sweep"
        contig.add_single_site(
            id=locus_id,
            coordinate=100,
        )
        extended_events = stdpopsim.selective_sweep(
            single_site_id=locus_id,
            population="pop_1",
            mutation_generation_ago=mutation_generation_ago,
            start_generation_ago=start_generation_ago,
            end_generation_ago=end_generation_ago,
            selection_coeff=1000.0,  # so that mutation stays in non-source pop
            globally_adaptive=True,
        )
        seed = 876
        for _ in range(10):
            # The for loop is to avoid rare stochastic failure due to
            # mutation never migrating into the non-source population
            engine.simulate(
                demographic_model=model,
                contig=contig,
                samples=self.samples,
                extended_events=extended_events,
                slim_burn_in=1,
                logfile=logfile,
                logfile_interval=1,
                seed=seed,
            )
            p0_in_sweep, p0_outside_sweep, _ = self._fitness_per_generation(
                logfile=logfile,
                start_generation_ago=start_generation_ago,
                end_generation_ago=end_generation_ago,
                pop=0,
            )
            # Mutation is in non-source pop at start of sweep
            if p0_in_sweep[0] > 1:
                break
            seed += 1
        p1_in_sweep, p1_outside_sweep, _ = self._fitness_per_generation(
            logfile=logfile,
            start_generation_ago=start_generation_ago,
            end_generation_ago=end_generation_ago,
            pop=1,
        )
        assert np.all(p0_in_sweep > 1)
        assert np.all(p0_outside_sweep == 1)
        assert np.all(p1_in_sweep > 1)
        assert np.all(p1_outside_sweep == 1)

    @pytest.mark.usefixtures("tmp_path")
    def test_local_sweep(self, tmp_path):
        mutation_generation_ago = 100
        start_generation_ago = 50
        end_generation_ago = 30
        logfile = tmp_path / "sweep_restricted.logfile"
        engine = stdpopsim.get_engine("slim")
        model = self._get_island_model()
        contig = get_test_contig()
        locus_id = "sweep"
        contig.add_single_site(
            id=locus_id,
            coordinate=100,
        )
        extended_events = stdpopsim.selective_sweep(
            single_site_id=locus_id,
            population="pop_1",
            mutation_generation_ago=mutation_generation_ago,
            start_generation_ago=start_generation_ago,
            end_generation_ago=end_generation_ago,
            selection_coeff=0.1,
            globally_adaptive=False,
        )
        engine.simulate(
            demographic_model=model,
            contig=contig,
            samples=self.samples,
            extended_events=extended_events,
            slim_burn_in=1,
            logfile=logfile,
            logfile_interval=1,
            seed=987,
        )
        p0_in_sweep, p0_outside_sweep, _ = self._fitness_per_generation(
            logfile=logfile,
            start_generation_ago=start_generation_ago,
            end_generation_ago=end_generation_ago,
            pop=0,
        )
        p1_in_sweep, p1_outside_sweep, _ = self._fitness_per_generation(
            logfile=logfile,
            start_generation_ago=start_generation_ago,
            end_generation_ago=end_generation_ago,
            pop=1,
        )
        assert np.all(p0_in_sweep == 1)
        assert np.all(p0_outside_sweep == 1)
        assert np.all(p1_in_sweep > 1)
        assert np.all(p1_outside_sweep == 1)

    @pytest.mark.usefixtures("tmp_path")
    def test_sweeps_at_multiple_sites(self, tmp_path):
        logfile = tmp_path / "sweep_multi.logfile"
        engine = stdpopsim.get_engine("slim")
        contig = get_test_contig()
        model = self._get_island_model()
        mutation_generation_ago = 100
        ids = ["sweep1", "sweep2"]
        coords = [100, contig.length - 100]
        start_generation_agos = [mutation_generation_ago, mutation_generation_ago // 2]
        end_generation_agos = [0, 0]
        pop_ids = ["pop_0", "pop_1"]
        extended_events = []
        for locus_id, coord, start_generation_ago, end_generation_ago, pop in zip(
            ids, coords, start_generation_agos, end_generation_agos, pop_ids
        ):
            contig.add_single_site(
                id=locus_id,
                coordinate=coord,
            )
            extended_events += stdpopsim.selective_sweep(
                single_site_id=locus_id,
                population=pop,
                mutation_generation_ago=mutation_generation_ago,
                start_generation_ago=start_generation_ago,
                end_generation_ago=end_generation_ago,
                selection_coeff=1.0,
                globally_adaptive=False,
            )
        engine.simulate(
            demographic_model=model,
            contig=contig,
            samples=self.samples,
            extended_events=extended_events,
            slim_burn_in=1,
            logfile=logfile,
            logfile_interval=1,
            seed=531,
        )
        for i, _ in enumerate(pop_ids):
            in_sweep, outside_sweep, _ = self._fitness_per_generation(
                logfile=logfile,
                start_generation_ago=start_generation_agos[i],
                end_generation_ago=end_generation_agos[i],
                pop=i,
            )
            assert np.all(in_sweep > 1)
            assert np.all(outside_sweep == 1)

    @pytest.mark.usefixtures("tmp_path")
    def test_sweep_with_background_selection(self, tmp_path):
        logfile = tmp_path / "sweep_bgs.logfile"
        engine = stdpopsim.get_engine("slim")
        model = self._get_island_model()
        contig = get_test_contig()
        contig.add_dme(
            intervals=np.array([[0, contig.length // 2]], dtype="int"),
            DME=stdpopsim.DFE(
                id="BGS",
                description="deleterious",
                long_description="mutations",
                mutation_types=[
                    stdpopsim.MutationType(
                        distribution_type="e",
                        distribution_args=[-0.01],
                    )
                ],
            ),
        )
        locus_id = "sweep"
        mutation_generation_ago = 1000
        contig.add_single_site(
            id=locus_id,
            coordinate=100,
        )
        extended_events = stdpopsim.selective_sweep(
            single_site_id=locus_id,
            population="pop_1",
            mutation_generation_ago=mutation_generation_ago,
            selection_coeff=100.0,
            globally_adaptive=False,
        )
        engine.simulate(
            demographic_model=model,
            contig=contig,
            samples=self.samples,
            extended_events=extended_events,
            slim_burn_in=1,
            logfile=logfile,
            logfile_interval=1,
            seed=642,
        )
        p0_in_sweep, p0_outside_sweep, _ = self._fitness_per_generation(
            logfile=logfile,
            start_generation_ago=mutation_generation_ago,
            end_generation_ago=0,
            pop=0,
        )
        p1_in_sweep, p1_outside_sweep, _ = self._fitness_per_generation(
            logfile=logfile,
            start_generation_ago=mutation_generation_ago,
            end_generation_ago=0,
            pop=1,
        )
        # Population 0 = BGS only; Population 1 = BGS + sweep
        assert np.all(p0_in_sweep <= 1)
        assert np.all(p0_outside_sweep <= 1)
        assert np.all(p1_in_sweep > 1)
        assert np.all(p1_outside_sweep <= 1)


class TestSelectionCoeffFromMutation:

    species = stdpopsim.get_species("HomSap")
    model = stdpopsim.PiecewiseConstantSize(100)
    samples = {"pop_0": 5}
    dfe = stdpopsim.DFE(
        id="test",
        description="",
        long_description="",
        mutation_types=[
            stdpopsim.MutationType(distribution_type="f", distribution_args=[-0.01]),
            stdpopsim.MutationType(distribution_type="f", distribution_args=[0.0]),
        ],
        proportions=[0.5, 0.5],
    )

    def test_check_trait_0_is_fitness(self):
        engine = stdpopsim.get_engine("slim")
        contig = self.species.get_contig(length=20, mutation_rate=1e-2)
        contig.add_dme(np.array([[0, contig.length // 2]]), self.dfe)
        ts = engine.simulate(
            demographic_model=self.model,
            contig=contig,
            samples=self.samples,
            slim_burn_in=10,
            seed=753,
        )

        # We just want to make sure this doesn't trigger a value error, but we
        # can check to make sure that it computes the right thing, too
        s = stdpopsim.selection_coeff_from_mutation(ts, ts.mutation(0))
        assert np.isclose(s, -0.01) or np.isclose(s, 0.0)

        tables = ts.dump_tables()
        md = tables.metadata
        md["SLiM"]["traits"][0]["name"] = "notfitnessT"
        tables.metadata = md
        ts = tables.tree_sequence()
        with pytest.raises(ValueError, match="The first trait"):
            stdpopsim.selection_coeff_from_mutation(ts, ts.mutation(0))

    def test_stacked(self):
        engine = stdpopsim.get_engine("slim")
        contig = self.species.get_contig(length=20, mutation_rate=1e-2)
        contig.add_dme(np.array([[0, contig.length // 2]]), self.dfe)
        idx = 0
        while True:
            idx += 1
            ts = engine.simulate(
                demographic_model=self.model,
                contig=contig,
                samples=self.samples,
                slim_burn_in=10,
                seed=753 + idx,
            )
            is_stacked = [len(m.metadata["slim_ids"]) > 1 for m in ts.mutations()]
            if any(is_stacked):
                break
        md = pyslim.mutation_metadata(ts)
        selection_coeffs = [
            stdpopsim.selection_coeff_from_mutation(ts, m, md, False)
            for m in ts.mutations()
        ]
        assert np.all(
            np.logical_or(
                np.isclose(selection_coeffs, -0.01),
                np.isclose(selection_coeffs, 0.0),
            )
        )

        # make sure that using precomputed metadata matches recomputing the
        # metadata each time
        for i in range(5):
            this_s = stdpopsim.selection_coeff_from_mutation(
                ts, ts.mutation(i), check_trait_0_is_fitness=False
            )
            assert selection_coeffs[i] == this_s

    def test_msprime(self):
        engine = stdpopsim.get_engine("msprime")
        contig = self.species.get_contig(length=20, mutation_rate=1e-2)
        idx = 0
        while True:
            idx += 1
            ts = engine.simulate(
                demographic_model=self.model,
                contig=contig,
                samples=self.samples,
                seed=864 + idx,
            )
            if ts.num_mutations > 0:
                break
        selection_coeffs = [
            stdpopsim.selection_coeff_from_mutation(ts, m) for m in ts.mutations()
        ]
        assert np.allclose(selection_coeffs, 0.0)

    def test_errors(self):
        engine = stdpopsim.get_engine("msprime")
        contig = self.species.get_contig(length=20, mutation_rate=1e-2)
        idx = 0
        while True:
            idx += 1
            ts = engine.simulate(
                demographic_model=self.model,
                contig=contig,
                samples=self.samples,
                seed=975 + idx,
            )
            if ts.num_mutations > 0:
                break
        with pytest.raises(ValueError, match="must be a"):
            stdpopsim.selection_coeff_from_mutation("foo", next(ts.mutations()))
        with pytest.raises(ValueError, match="must be a"):
            stdpopsim.selection_coeff_from_mutation(ts, "bar")


class TestPopSizes:
    """
    Test that population sizes are set correctly.
    Thanks to discretization artifacts, this is a bit tricky in phases
    of exponential growth: suppose we are growing at rate r for the
    time period [t, t+T), starting from size x. In discrete time, at
    time t we set the size to x; then subsequently we re-set the size
    only T-1 times. (One consideration is that we re-set sizes in `late`,
    which doesn't take effect until the next tick, so a reset in the final
    time step has no effect.) This means that the continuous-time msprime model
    that we base this on is growing for total time T, but the SLiM model grows
    in T-1 time steps. Furthermore, we'd like both the final and initial sizes
    to be exactly what they are supposed to be. This amounts to approximating
    exp(r*t) over the interval [0,T] by exp(r*t*T/(T-1)). Probably something
    nicer could be done, but this is close. The approximation is better for
    smaller growth rates.
    """

    def verify_pop_sizes(self, model, samples, generation_time=1, Q=1):
        species = stdpopsim.get_species("HomSap")
        contig = species.get_contig("chr17", left=1e7, right=1e7 + 1e4)
        engine = stdpopsim.get_engine("slim")
        sp_model = stdpopsim.DemographicModel(
            id="test",
            description="foo",
            long_description="fooooooo",
            generation_time=generation_time,
            model=model,
        )
        ts = engine.simulate(
            sp_model,
            contig,
            samples,
            seed=123,
            slim_burn_in=0.0,
            verbosity=3,
            slim_scaling_factor=Q,
        )
        slim_sizes = ts.metadata["SLiM"]["user_metadata"]["population_sizes"][0]
        dd = model.debug()
        T = ts.metadata["SLiM"]["cycle"]
        for pop in slim_sizes:
            k = [x.name for x in model.populations].index(pop)
            pop_t = np.array(slim_sizes[pop][0]["t"])
            pop_N = np.array(slim_sizes[pop][0]["N"])
            # Mostly we expect dd_N and pop_N to be close; however, time
            # discretization artifacts and the fact that addSubpopSplit
            # is recorded by the logging differently than setSubpopulationSize
            # means we need to check the adjacent time interval as well.
            dd_N = dd.population_size_trajectory(np.floor((T - pop_t) * Q))[:, k] / Q
            dd_N1 = (
                dd.population_size_trajectory(np.floor((T - pop_t + 1) * Q))[:, k] / Q
            )
            assert np.all(
                np.logical_or(
                    np.isclose(pop_N, dd_N, rtol=0.01),
                    np.isclose(pop_N, dd_N1, rtol=0.01),
                )
            )

    @pytest.mark.filterwarnings("ignore::stdpopsim.SLiMScalingFactorWarning")
    @pytest.mark.parametrize("generation_time", [1, 3])
    @pytest.mark.parametrize("Q", [1, 3])
    def test_pop_growth(self, generation_time, Q):
        model = msprime.Demography()
        model.add_population(initial_size=300, name="pop_0", growth_rate=0.003)
        model.add_population_parameters_change(time=100, growth_rate=0.0)
        samples = {"pop_0": int(300 / Q)}
        self.verify_pop_sizes(model, samples, generation_time=generation_time, Q=Q)

    @pytest.mark.filterwarnings("ignore::stdpopsim.SLiMScalingFactorWarning")
    @pytest.mark.parametrize("generation_time", [1, 3])
    @pytest.mark.parametrize("Q", [1, 3])
    def test_pop_resize(self, generation_time, Q):
        model = msprime.Demography()
        model.add_population(initial_size=300, name="pop_0")
        model.add_population_parameters_change(time=10, initial_size=160)
        model.add_population_parameters_change(time=20, initial_size=450)
        samples = {"pop_0": int(300 / Q)}
        self.verify_pop_sizes(model, samples, generation_time=generation_time, Q=Q)

    @pytest.mark.filterwarnings("ignore::stdpopsim.SLiMScalingFactorWarning")
    @pytest.mark.parametrize("generation_time", [1, 3])
    @pytest.mark.parametrize("Q", [1, 3])
    def test_pop_split(self, generation_time, Q):
        model = msprime.Demography()
        model.add_population(initial_size=300, name="pop_0")
        model.add_population(initial_size=210, name="pop_1", growth_rate=0.001)
        model.add_population(initial_size=420, name="pop_2", growth_rate=-0.001)
        model.add_population_split(
            time=150, derived=["pop_1", "pop_2"], ancestral="pop_0"
        )
        samples = {"pop_1": int(210 / Q), "pop_2": int(420 / Q)}
        self.verify_pop_sizes(model, samples, generation_time=generation_time, Q=Q)


class TestPloidy:
    """
    Test that population sizes used in SLiM engine are scaled correctly
    with regards to ploidy.

    - Check that (diploid) population size used in SLiM simulation equals
    model population size * ploidy / 2.

    - Check that `recap_epoch` returned by `slim_makescript`, used to parameterize
    recapitation with msprime, contains population size from the original model
    (e.g. # of individuals).

    - Check that individuals in tree sequence are haploid/diploid.
    """

    @pytest.mark.filterwarnings("ignore::stdpopsim.SLiMScalingFactorWarning")
    @pytest.mark.usefixtures("caplog")
    def test_slim_population_size_haploid(self, caplog):
        N = 100
        engine = stdpopsim.get_engine("slim")
        contig = stdpopsim.Contig.basic_contig(length=1000, ploidy=1)
        model = stdpopsim.PiecewiseConstantSize(N)
        with caplog.at_level(logging.DEBUG):
            engine.simulate(model, contig, samples={"pop_0": 2}, verbosity=2)
        log_str = " ".join([rec.getMessage() for rec in caplog.records])
        # match: "1: p = sim.addSubpop(0, <SLiM population size>);"
        extract_ne = re.compile(".+1: p = sim.addSubpop\\(0, ([0-9]+)\\).+")
        match = extract_ne.match(log_str)
        assert match is not None
        (Nslim,) = match.groups()
        assert int(Nslim) == int(N / 2)

    @pytest.mark.filterwarnings("ignore::stdpopsim.SLiMScalingFactorWarning")
    @pytest.mark.usefixtures("caplog")
    def test_slim_population_size_diploid(self, caplog):
        N = 100
        engine = stdpopsim.get_engine("slim")
        contig = stdpopsim.Contig.basic_contig(length=1000, ploidy=2)
        model = stdpopsim.PiecewiseConstantSize(N)
        with caplog.at_level(logging.DEBUG):
            engine.simulate(model, contig, samples={"pop_0": 2}, verbosity=2, seed=9)
        log_str = " ".join([rec.getMessage() for rec in caplog.records])
        # match: "1: p = sim.addSubpop(0, <SLiM population size>);"
        extract_ne = re.compile(".+1: p = sim.addSubpop\\(0, ([0-9]+)\\).+")
        match = extract_ne.match(log_str)
        assert match is not None
        (Nslim,) = match.groups()
        assert int(Nslim) == int(N)

    @pytest.mark.filterwarnings("ignore::stdpopsim.SLiMScalingFactorWarning")
    def test_recap_population_size(self):
        N = 100
        model = stdpopsim.PiecewiseConstantSize(N)
        for ploidy in [1, 2]:
            contig = stdpopsim.Contig.basic_contig(length=1000, ploidy=ploidy)
            sample_sets = model.get_sample_sets({"pop_0": 2}, ploidy=contig.ploidy)
            rate_map = stdpopsim.get_slim_mutation_rate_map(contig)
            with open(os.devnull, "w") as scriptfile:
                recap_epoch = stdpopsim.slim_makescript(
                    scriptfile,
                    "unused",
                    model,
                    contig,
                    sample_sets,
                    traits_model=stdpopsim.TraitsModel(),
                    extended_events=None,
                    scaling_factor=1,
                    burn_in=0,
                    slim_rate_map=rate_map,
                )
            assert int(recap_epoch.populations[0].start_size) == N

    @pytest.mark.filterwarnings("ignore::stdpopsim.SLiMScalingFactorWarning")
    def test_individual_ploidy(self):
        N = 100
        model = stdpopsim.PiecewiseConstantSize(N)
        engine = stdpopsim.get_engine("slim")
        for ploidy in [1, 2]:
            contig = stdpopsim.Contig.basic_contig(length=1000, ploidy=ploidy)
            ts = engine.simulate(model, contig, samples={"pop_0": 2}, seed=8)
            assert ts.num_individuals == 2
            assert ts.num_samples == 2 * ploidy
            individual = ts.tables.nodes.individual
            assert len(np.unique(individual[: ts.num_samples])) == ts.num_individuals

    def test_haploidize_individuals(self):
        N = 100
        model = stdpopsim.PiecewiseConstantSize(N)
        engine = stdpopsim.get_engine("slim")
        contig = stdpopsim.Contig.basic_contig(length=1000, ploidy=2)
        ts = engine.simulate(model, contig, samples={"pop_0": 3}, seed=7)
        ts_hap = stdpopsim.utils.haploidize_individuals(ts)
        assert ts_hap.num_individuals == ts.num_individuals * 2
        for i, j in zip(ts.samples(), ts_hap.samples()):
            assert i == j
            ind_i = ts.nodes_individual[i]
            ind_j = ts_hap.nodes_individual[j]
            assert ts.tables.individuals[ind_i] == ts_hap.tables.individuals[ind_j]


class TestSpeciesProperties:

    def test_separate_sexes(self):
        N = 100
        model = stdpopsim.PiecewiseConstantSize(N)
        engine = stdpopsim.get_engine("slim")
        for sp, ans in [("HomSap", True), ("AraTha", False)]:
            species = stdpopsim.get_species(sp)
            contig = species.get_contig("chr1", left=1e7, right=1e7 + 1e4)
            ts = engine.simulate(model, contig, samples={"pop_0": 3}, seed=7)
            assert ts.metadata["SLiM"]["separate_sexes"] is ans

    def test_separate_sexes_default(self):
        N = 100
        model = stdpopsim.PiecewiseConstantSize(N)
        engine = stdpopsim.get_engine("slim")
        contig1 = stdpopsim.Contig.basic_contig(length=1000, ploidy=2)
        ts = engine.simulate(model, contig1, samples={"pop_0": 3}, seed=7)
        # default
        assert ts.metadata["SLiM"]["separate_sexes"] is False
        contig1.species.separate_sexes = True
        ts = engine.simulate(model, contig1, samples={"pop_0": 3}, seed=7)
        assert ts.metadata["SLiM"]["separate_sexes"] is True
        # check that each contig gets its own Species, so modifying one
        # doesn't change the other's properties
        contig2 = stdpopsim.Contig.basic_contig(length=1000, ploidy=2)
        ts = engine.simulate(model, contig2, samples={"pop_0": 3}, seed=7)
        assert ts.metadata["SLiM"]["separate_sexes"] is False


@pytest.mark.filterwarnings(
    "ignore::stdpopsim.UnspecifiedSLiMWarning",
    "ignore::stdpopsim.SLiMScalingFactorWarning",
    "ignore::UserWarning",
)
class TestTraits:
    traits = [
        stdpopsim.Trait(id="add1", type="additive"),
        stdpopsim.Trait(id="add2", type="additive"),
        stdpopsim.Trait(id="mult", type="multiplicative"),
    ]
    demography = msprime.Demography()
    demography.add_population(name="A", initial_size=100)
    demography.add_population(name="B", initial_size=50)
    demography.add_population(name="anc", initial_size=20)
    demography.add_population_split(time=30, derived=["A", "B"], ancestral="anc")
    demography = stdpopsim.DemographicModel(
        id="traits_test_model",
        description="a model for testing traits",
        long_description="aa mmooddeell ffoorr tteessttiinngg ttrraaiittss",
        generation_time=2,
        model=demography,
    )
    engine = stdpopsim.get_engine("slim")
    species = stdpopsim.get_species("HomSap")

    def test_slim_existence_alignment(self):
        tm = stdpopsim.TraitsModel(traits=self.traits)
        tm.add_environment(
            id="env1",
            trait_ids=["add1", "add2"],
            distribution_type="mvn",
            distribution_args=[np.zeros(2), np.eye(2)],
        )
        tm.add_fitness_function(
            id="fit1",
            trait_ids=["add1"],
            function_type="gaussian",
            function_args=[np.zeros(1), np.eye(1)],
        )
        mt1 = stdpopsim.MutationType(
            trait_ids=["add1", "add2"],
            distribution_type="mvn",
            distribution_args=[np.zeros(2), 1e-4 * np.eye(2)],
        )
        mt2 = stdpopsim.MutationType(
            trait_ids=["mult"], distribution_type="e", distribution_args=[1]
        )
        old_style_demography = self.species.get_demographic_model("OutOfAfrica_3G09")

        contig = self.species.get_contig("chr1", left=0, right=100)
        dme = stdpopsim.DistributionOfMutationEffects(
            mutation_types=[mt1, mt2], proportions=[0.4, 0.6]
        )
        contig.add_dme(intervals=np.array([[0, 100]]), DME=dme)
        out, _ = capture_output(
            self.engine.simulate,
            old_style_demography,
            contig,
            samples={"YRI": 3},
            traits_model=tm,
            seed=7,
            slim_script=True,
        )
        # check that CHB was trimmed to end 848 generations ago (when it
        # becomes non-existent in the model)
        # we will strip all whitespace from the relevant check strings and the
        # SLiM output.
        env_str = "env_intervals.setValue(2,array(c(c(0.0),c(848.0)),c(1,2)));"
        fit_str = "fit_func_intervals.setValue(2,array(c(c(0.0),c(848.0)),c(1,2)));"
        assert env_str in re.sub(r"\s+", "", out)
        assert fit_str in re.sub(r"\s+", "", out)

        tm = stdpopsim.TraitsModel(traits=self.traits)
        tm.add_environment(
            id="env1",
            trait_ids=["add1", "add2"],
            distribution_type="mvn",
            distribution_args=[np.zeros(2), np.eye(2)],
            population_list=["CHB"],
            time_intervals=[[0, 100000]],
        )
        with pytest.raises(ValueError, match="An environment or a fitness"):
            out, _ = capture_output(
                self.engine.simulate,
                old_style_demography,
                contig,
                samples={"YRI": 3},
                traits_model=tm,
                seed=7,
                slim_script=True,
            )
        tm = stdpopsim.TraitsModel(traits=self.traits)
        tm.add_fitness_function(
            id="fit1",
            trait_ids=["add1"],
            function_type="gaussian",
            function_args=[np.zeros(1), np.eye(1)],
            population_list=["CHB"],
            time_intervals=[[0, 100000]],
        )
        with pytest.raises(ValueError, match="An environment or a fitness"):
            out, _ = capture_output(
                self.engine.simulate,
                old_style_demography,
                contig,
                samples={"YRI": 3},
                traits_model=tm,
                seed=7,
                slim_script=True,
            )

    def test_traits_defined(self):
        tm = stdpopsim.TraitsModel(traits=self.traits)

        mt1 = stdpopsim.MutationType(
            trait_ids=["add1"], distribution_type="n", distribution_args=[0, 1e-4]
        )
        mt2 = stdpopsim.MutationType(
            trait_ids=["add1", "add2"],
            distribution_type="mvn",
            distribution_args=[np.zeros(2), 1e-4 * np.eye(2)],
        )
        mt3 = stdpopsim.MutationType(
            trait_ids=["mult"], distribution_type="e", distribution_args=[1]
        )

        contig = self.species.get_contig("chr1", left=0, right=100)
        dme = stdpopsim.DistributionOfMutationEffects(
            mutation_types=[mt1, mt2, mt3], proportions=[0.3, 0.6, 0.1]
        )
        contig.add_dme(intervals=np.array([[0, 100]]), DME=dme)
        ts = self.engine.simulate(
            self.demography, contig, samples={"A": 3}, traits_model=tm, seed=7
        )

        slim_traits = ts.metadata["SLiM"]["traits"]
        assert [
            stdpopsim.Trait(id="fitness", type="multiplicative")
        ] + self.traits == tm.traits
        assert len(tm.traits) == len(slim_traits)
        for t, slim_t in zip(tm.traits, slim_traits):
            print(slim_t)
            assert t.id + "T" == slim_t["name"]
            assert t.type == slim_t["type"]

        contig = self.species.get_contig("chr1", left=0, right=100)
        dme = stdpopsim.DistributionOfMutationEffects(
            mutation_types=[mt2, mt3], proportions=[0.5, 0.5]
        )
        contig.add_dme(intervals=np.array([[0, 100]]), DME=dme)
        ts = self.engine.simulate(
            self.demography, contig, samples={"A": 3}, traits_model=tm, seed=7
        )
        assert [
            stdpopsim.Trait(id="fitness", type="multiplicative")
        ] + self.traits == tm.traits
        assert len(tm.traits) == len(slim_traits)
        for t, slim_t in zip(tm.traits, slim_traits):
            print(slim_t)
            assert t.id + "T" == slim_t["name"]
            assert t.type == slim_t["type"]

    def test_check_traits_model_contig_consistency_errors(self):
        tm = stdpopsim.TraitsModel(traits=self.traits)
        mt1 = stdpopsim.MutationType(
            trait_ids=["add1"], distribution_type="n", distribution_args=[0, 1e-4]
        )
        mt2 = stdpopsim.MutationType(
            trait_ids=["add1", "add2"],
            distribution_type="mvn",
            distribution_args=[np.zeros(2), 1e-4 * np.eye(2)],
        )
        mt3 = stdpopsim.MutationType(
            trait_ids=["mult"], distribution_type="e", distribution_args=[1]
        )
        mt4 = stdpopsim.MutationType(
            trait_ids=["num_nostrils"], distribution_type="f", distribution_args=[4]
        )

        contig = self.species.get_contig("chr1", left=0, right=100)
        dme = stdpopsim.DistributionOfMutationEffects(
            mutation_types=[mt2, mt3, mt4], proportions=[0.5, 0.4, 0.1]
        )
        contig.add_dme(intervals=np.array([[0, 100]]), DME=dme)

        with pytest.raises(ValueError, match="MutationTypes contain"):
            self.engine.simulate(
                self.demography, contig, samples={"A": 3}, traits_model=tm, seed=7
            )

        contig = self.species.get_contig("chr1", left=0, right=100)
        dme = stdpopsim.DistributionOfMutationEffects(
            mutation_types=[mt1, mt2], proportions=[0.2, 0.8]
        )
        contig.add_dme(intervals=np.array([[0, 100]]), DME=dme)

        with pytest.warns(stdpopsim.SLiMTraitsWarning, match="There is a trait in"):
            self.engine.simulate(
                self.demography, contig, samples={"A": 3}, traits_model=tm, seed=7
            )

        # covers all of the traits but doesn't overlap
        contig = self.species.get_contig("chr1", left=0, right=100)
        dme = stdpopsim.DistributionOfMutationEffects(
            mutation_types=[mt1, mt2, mt3], proportions=[0.2, 0.7, 0.1]
        )
        contig.add_dme(intervals=np.array([[200, 1000]]), DME=dme)

        with pytest.warns(stdpopsim.SLiMTraitsWarning, match="There is a trait in"):
            self.engine.simulate(
                self.demography, contig, samples={"A": 3}, traits_model=tm, seed=7
            )

    # the traits model gets deep copied and modified at the
    # beginning of slim_engine.simulate. We want to make sure here that that
    # modification doesn't percolate back to the traits model
    # provided by the user.
    def test_traits_deepcopy(self):
        tm = stdpopsim.TraitsModel(traits=self.traits)
        pops_fit = ["A", "B"]
        tm.add_fitness_function(
            id="main",
            trait_ids=["add1"],
            function_type="gaussian",
            function_args=[np.zeros(1), np.eye(1)],
            time_intervals=[(0, 1)],
            population_list=pops_fit,
        )
        pops_env = ["A", "B", "anc"]
        tm.add_environment(
            id="env1",
            trait_ids=["add1", "add2"],
            distribution_type="mvn",
            distribution_args=[np.zeros(2), np.eye(2)],
            time_intervals=[(0, float("inf"))],
            population_list=pops_env,
        )

        contig = contig = self.species.get_contig("chr1", left=0, right=100)
        mt1 = stdpopsim.MutationType(
            trait_ids=["add1"], distribution_type="n", distribution_args=[0, 1e-4]
        )
        mt2 = stdpopsim.MutationType(
            trait_ids=["add2"], distribution_type="e", distribution_args=[1]
        )
        mt3 = stdpopsim.MutationType(
            trait_ids=["mult"], distribution_type="e", distribution_args=[1]
        )

        dme = stdpopsim.DistributionOfMutationEffects(
            mutation_types=[mt1, mt2, mt3], proportions=[0.3, 0.6, 0.1]
        )
        contig.add_dme(intervals=np.array([[0, 100]]), DME=dme)

        self.engine.simulate(
            self.demography,
            contig,
            samples={"A": 3},
            traits_model=tm,
            seed=7,
        )
        assert tm.fitness_functions[0].population_list == pops_fit
        assert tm.environments[0].population_list == pops_env

    def test_simulation_start_time(self):
        # check if we have a fitness function or environment that pre-dates the
        # demography, then the oldest event should be relative to that.
        tm = stdpopsim.TraitsModel(traits=self.traits)
        mt1 = stdpopsim.MutationType(
            trait_ids=["add1", "add2"],
            distribution_type="mvn",
            distribution_args=[np.zeros(2), 1e-4 * np.eye(2)],
        )
        mt2 = stdpopsim.MutationType(
            trait_ids=["mult"], distribution_type="e", distribution_args=[1]
        )
        contig = self.species.get_contig("chr1", left=0, right=100)
        dme = stdpopsim.DistributionOfMutationEffects(
            mutation_types=[mt1, mt2], proportions=[0.5, 0.5]
        )
        contig.add_dme(intervals=np.array([[0, 100]]), DME=dme)

        ts = self.engine.simulate(
            self.demography, contig, samples={"A": 3}, traits_model=tm, seed=7
        )
        assert ts.metadata["SLiM"]["tick"] == 231

        tm.add_environment(
            id="env1",
            trait_ids=["add1", "add2"],
            distribution_type="mvn",
            distribution_args=[np.zeros(2), np.eye(2)],
            time_intervals=[(0, float("inf"))],
        )
        ts = self.engine.simulate(
            self.demography, contig, samples={"A": 3}, traits_model=tm, seed=7
        )
        assert ts.metadata["SLiM"]["tick"] == 231

        tm.add_environment(
            id="env2",
            trait_ids=["add1", "add2"],
            distribution_type="mvn",
            distribution_args=[np.zeros(2), np.eye(2)],
            time_intervals=[(0, float("inf"))],
            population_list=["A"],
        )
        ts = self.engine.simulate(
            self.demography, contig, samples={"A": 3}, traits_model=tm, seed=7
        )
        assert ts.metadata["SLiM"]["tick"] == 231

        tm.add_environment(
            id="env3",
            trait_ids=["add1", "add2"],
            distribution_type="mvn",
            distribution_args=[np.zeros(2), np.eye(2)],
            time_intervals=[(30, float("inf"))],
            population_list=["anc"],
        )
        ts = self.engine.simulate(
            self.demography, contig, samples={"A": 3}, traits_model=tm, seed=7
        )
        assert ts.metadata["SLiM"]["tick"] == 231

        tm.add_environment(
            id="env4",
            trait_ids=["add1", "add2"],
            distribution_type="mvn",
            distribution_args=[np.zeros(2), np.eye(2)],
            time_intervals=[(0, 50)],
        )
        ts = self.engine.simulate(
            self.demography, contig, samples={"A": 3}, traits_model=tm, seed=7
        )
        assert ts.metadata["SLiM"]["tick"] == 251

        tm.add_environment(
            id="env5",
            trait_ids=["add1", "add2"],
            distribution_type="mvn",
            distribution_args=[np.zeros(2), np.eye(2)],
            time_intervals=[(50, 70)],
            population_list=["anc"],
        )
        ts = self.engine.simulate(
            self.demography, contig, samples={"A": 3}, traits_model=tm, seed=7
        )
        assert ts.metadata["SLiM"]["tick"] == 271

        tm = stdpopsim.TraitsModel(traits=self.traits)
        tm.add_fitness_function(
            id="fit1",
            trait_ids=["add1", "add2"],
            function_type="gaussian",
            function_args=[np.zeros(2), np.eye(2)],
            time_intervals=[(0, float("inf"))],
        )
        ts = self.engine.simulate(
            self.demography, contig, samples={"A": 3}, traits_model=tm, seed=7
        )
        assert ts.metadata["SLiM"]["tick"] == 231

        tm.add_fitness_function(
            id="fit2",
            trait_ids=["add1", "add2"],
            function_type="gaussian",
            function_args=[np.zeros(2), np.eye(2)],
            time_intervals=[(0, float("inf"))],
            population_list=["A"],
        )
        ts = self.engine.simulate(
            self.demography, contig, samples={"A": 3}, traits_model=tm, seed=7
        )
        assert ts.metadata["SLiM"]["tick"] == 231

        tm.add_fitness_function(
            id="fit3",
            trait_ids=["add1", "add2"],
            function_type="gaussian",
            function_args=[np.zeros(2), np.eye(2)],
            time_intervals=[(30, float("inf"))],
            population_list=["anc"],
        )
        ts = self.engine.simulate(
            self.demography, contig, samples={"A": 3}, traits_model=tm, seed=7
        )
        assert ts.metadata["SLiM"]["tick"] == 231

        tm.add_fitness_function(
            id="fit4",
            trait_ids=["add1", "add2"],
            function_type="gaussian",
            function_args=[np.zeros(2), np.eye(2)],
            time_intervals=[(0, 50)],
        )
        ts = self.engine.simulate(
            self.demography, contig, samples={"A": 3}, traits_model=tm, seed=7
        )
        assert ts.metadata["SLiM"]["tick"] == 251

        tm.add_fitness_function(
            id="fit5",
            trait_ids=["add1", "add2"],
            function_type="gaussian",
            function_args=[np.zeros(2), np.eye(2)],
            time_intervals=[(50, 70)],
            population_list=["anc"],
        )
        ts = self.engine.simulate(
            self.demography, contig, samples={"A": 3}, traits_model=tm, seed=7
        )
        assert ts.metadata["SLiM"]["tick"] == 271

    # in test_environment, we check to make sure that environments are applied
    # where and when we think they are being applied. All of those tests use
    # "mvn" distributed environments.   Here we test to make sure that other
    # kinds of distributions have the distribution we think they have.
    def test_environment_distributions(self):
        samples = [
            msprime.SampleSet(100, "A", 0, 2),
            msprime.SampleSet(100, "A", 29, 2),
            msprime.SampleSet(50, "B", 0, 2),
            msprime.SampleSet(50, "B", 29, 2),
            msprime.SampleSet(20, "anc", 30, 2),
        ]

        contig = self.species.get_contig("chr1", left=0, right=100)

        # test distribution "f"
        tm = stdpopsim.TraitsModel(traits=self.traits)
        tm.add_environment(
            id="env1", trait_ids=["add1"], distribution_type="f", distribution_args=[1]
        )
        with pytest.raises(NotImplementedError, match="Environment distribution"):
            self.engine.simulate(
                self.demography, contig, samples=samples, traits_model=tm, seed=7
            )

        # test distribution "n"
        tm = stdpopsim.TraitsModel(traits=self.traits)
        tm.add_environment(
            id="env1",
            trait_ids=["add1"],
            distribution_type="n",
            distribution_args=[0, 0.5],
        )
        with pytest.raises(NotImplementedError, match="Environment distribution"):
            self.engine.simulate(
                self.demography, contig, samples=samples, traits_model=tm, seed=7
            )

    def test_environments(self):
        samples = [
            msprime.SampleSet(100, "A", 0, 2),
            msprime.SampleSet(100, "A", 29, 2),
            msprime.SampleSet(50, "B", 0, 2),
            msprime.SampleSet(50, "B", 29, 2),
            msprime.SampleSet(20, "anc", 30, 2),
        ]

        pop_time_pairs = [("A", 0), ("A", 29), ("B", 0), ("B", 29), ("anc", 30)]

        contig = self.species.get_contig("chr1", left=0, right=100)

        # test all time all populations
        tm = stdpopsim.TraitsModel(traits=self.traits)
        tm.add_environment(
            id="env1",
            trait_ids=["add1", "add2"],
            distribution_type="mvn",
            distribution_args=[np.array([-100, 100]), np.eye(2) * np.array([1, 100])],
        )
        ts = self.engine.simulate(
            self.demography, contig, samples=samples, traits_model=tm, seed=7
        )
        mean_values = {}
        variances = {}
        observations = {}
        for p, t in pop_time_pairs:
            mean_values[(p, t)] = (-100, 100)
            variances[(p, t)] = (1, 100)
            observations[(p, t)] = []
        for ind in ts.individuals():
            p = ["A", "B", "anc"][ind.metadata["subpopulation"]]
            t = ts.node(ind.nodes[0]).time
            assert ind.metadata["per_trait"][1]["phenotype"] < 0
            assert ind.metadata["per_trait"][2]["phenotype"] > 0
            observations[(p, t)].append(
                (
                    ind.metadata["per_trait"][1]["phenotype"],
                    ind.metadata["per_trait"][2]["phenotype"],
                )
            )
        for k, v in mean_values.items():
            obs1 = np.mean(list(zip(*observations[k]))[0])
            obs2 = np.mean(list(zip(*observations[k]))[1])
            num_inds = len(observations[k])
            tol1 = 5 * np.sqrt(variances[k][0] / num_inds)
            tol2 = 5 * np.sqrt(variances[k][1] / num_inds)

            assert obs1 >= v[0] - tol1 and obs1 <= v[0] + tol1
            assert obs2 >= v[1] - tol2 and obs2 <= v[1] + tol2

        for k, v in variances.items():
            obs1 = np.var(list(zip(*observations[k]))[0])
            obs2 = np.var(list(zip(*observations[k]))[1])
            num_inds = len(observations[k])
            # these are off by a factor of (n-1)/n or something, but
            # being within 5 standard deviations should be fine regardless of
            # these details. Same with using a biased estimator.
            tol1 = 5 * np.sqrt(2 * variances[k][0] ** 2 / num_inds)
            tol2 = 5 * np.sqrt(2 * variances[k][1] ** 2 / num_inds)
            assert obs1 >= v[0] - tol1 and obs1 <= v[0] + tol1
            assert obs2 >= v[1] - tol2 and obs2 <= v[1] + tol2

        # test a population-specific environment. Also swap traits to make sure
        # it still works
        tm = stdpopsim.TraitsModel(traits=self.traits)
        tm.add_environment(
            id="env1",
            trait_ids=["add2", "add1"],
            distribution_type="mvn",
            distribution_args=[np.array([-100, 100]), np.eye(2) * np.array([1, 100])],
            population_list=["A"],
        )
        ts = self.engine.simulate(
            self.demography, contig, samples=samples, traits_model=tm, seed=7
        )
        mean_values = {}
        variances = {}
        observations = {}
        for p, t in pop_time_pairs:
            if p == "A":
                mean_values[(p, t)] = (-100, 100)
                variances[(p, t)] = (1, 100)
            else:
                mean_values[(p, t)] = (0, 0)
                variances[(p, t)] = (0, 0)
            observations[(p, t)] = []
        for ind in ts.individuals():
            p = ["A", "B", "anc"][ind.metadata["subpopulation"]]
            t = ts.node(ind.nodes[0]).time
            if p == "A":
                assert ind.metadata["per_trait"][2]["phenotype"] < 0
                assert ind.metadata["per_trait"][1]["phenotype"] > 0
            else:
                assert ind.metadata["per_trait"][1]["phenotype"] == 0
                assert ind.metadata["per_trait"][2]["phenotype"] == 0
            observations[(p, t)].append(
                (
                    ind.metadata["per_trait"][2]["phenotype"],
                    ind.metadata["per_trait"][1]["phenotype"],
                )
            )
        for k, v in mean_values.items():
            obs1 = np.mean(list(zip(*observations[k]))[0])
            obs2 = np.mean(list(zip(*observations[k]))[1])
            num_inds = len(observations[k])
            tol1 = 5 * np.sqrt(variances[k][0] / num_inds)
            tol2 = 5 * np.sqrt(variances[k][1] / num_inds)

            assert obs1 >= v[0] - tol1 and obs1 <= v[0] + tol1
            assert obs2 >= v[1] - tol2 and obs2 <= v[1] + tol2

        for k, v in variances.items():
            obs1 = np.var(list(zip(*observations[k]))[0])
            obs2 = np.var(list(zip(*observations[k]))[1])
            num_inds = len(observations[k])
            tol1 = 5 * np.sqrt(2 * variances[k][0] ** 2 / num_inds)
            tol2 = 5 * np.sqrt(2 * variances[k][1] ** 2 / num_inds)
            assert obs1 >= v[0] - tol1 and obs1 <= v[0] + tol1
            assert obs2 >= v[1] - tol2 and obs2 <= v[1] + tol2

        # now a time-specific one, and we'll try an environment with
        # correlated effects
        tm = stdpopsim.TraitsModel(traits=self.traits)
        tm.add_environment(
            id="env1",
            trait_ids=["add1", "add2"],
            distribution_type="mvn",
            distribution_args=[
                np.array([-100, 100]),
                0.01 * np.eye(2) + 0.99 * np.ones((2, 2)),
            ],
            time_intervals=[[29, 30], [0, 1]],
        )
        ts = self.engine.simulate(
            self.demography, contig, samples=samples, traits_model=tm, seed=7
        )
        mean_values = {}
        variances = {}
        covariances = {}
        observations = {}
        for p, t in pop_time_pairs:
            if t == 0 or t == 29:
                mean_values[(p, t)] = (-100, 100)
                variances[(p, t)] = (1, 1)
                covariances[(p, t)] = 0.99
            else:
                mean_values[(p, t)] = (0, 0)
                variances[(p, t)] = (0, 0)
                covariances[(p, t)] = 0
            observations[(p, t)] = []
        for ind in ts.individuals():
            p = ["A", "B", "anc"][ind.metadata["subpopulation"]]
            t = ts.node(ind.nodes[0]).time
            if t == 0 or t == 29:
                assert ind.metadata["per_trait"][1]["phenotype"] < 0, t
                assert ind.metadata["per_trait"][2]["phenotype"] > 0, t
            else:
                assert ind.metadata["per_trait"][1]["phenotype"] == 0
                assert ind.metadata["per_trait"][2]["phenotype"] == 0
            observations[(p, t)].append(
                (
                    ind.metadata["per_trait"][1]["phenotype"],
                    ind.metadata["per_trait"][2]["phenotype"],
                )
            )
        for k, v in mean_values.items():
            obs1 = np.mean(list(zip(*observations[k]))[0])
            obs2 = np.mean(list(zip(*observations[k]))[1])
            num_inds = len(observations[k])
            tol1 = 5 * np.sqrt(variances[k][0] / num_inds)
            tol2 = 5 * np.sqrt(variances[k][1] / num_inds)

            assert obs1 >= v[0] - tol1 and obs1 <= v[0] + tol1
            assert obs2 >= v[1] - tol2 and obs2 <= v[1] + tol2

        for k, v in variances.items():
            obs1 = np.var(list(zip(*observations[k]))[0])
            obs2 = np.var(list(zip(*observations[k]))[1])
            num_inds = len(observations[k])
            tol1 = 5 * np.sqrt(2 * variances[k][0] ** 2 / num_inds)
            tol2 = 5 * np.sqrt(2 * variances[k][1] ** 2 / num_inds)
            assert obs1 >= v[0] - tol1 and obs1 <= v[0] + tol1
            assert obs2 >= v[1] - tol2 and obs2 <= v[1] + tol2

        for k, v in covariances.items():
            obs = np.cov(
                list(zip(*observations[k]))[0], list(zip(*observations[k]))[1]
            )[0, 1]
            num_inds = len(observations[k])
            tol = 5 * np.sqrt((variances[k][0] * variances[k][1] + v**2) / num_inds)
            assert obs >= v - tol and obs <= v + tol

        # finally a population-specific, time-specific one
        tm = stdpopsim.TraitsModel(traits=self.traits)
        tm.add_environment(
            id="env1",
            trait_ids=["add1", "add2"],
            distribution_type="mvn",
            distribution_args=[np.array([-100, 100]), np.eye(2) * np.array([1, 100])],
            population_list=["A", "B"],
            time_intervals=[[29, 30], [1, 10]],
        )
        ts = self.engine.simulate(
            self.demography, contig, samples=samples, traits_model=tm, seed=7
        )
        mean_values = {}
        variances = {}
        observations = {}
        for p, t in pop_time_pairs:
            if (p == "A" or p == "B") and t == 29:
                mean_values[(p, t)] = (-100, 100)
                variances[(p, t)] = (1, 100)
            else:
                mean_values[(p, t)] = (0, 0)
                variances[(p, t)] = (0, 0)
            observations[(p, t)] = []
        for ind in ts.individuals():
            p = ["A", "B", "anc"][ind.metadata["subpopulation"]]
            t = ts.node(ind.nodes[0]).time
            if (p == "A" or p == "B") and t == 29:
                assert ind.metadata["per_trait"][1]["phenotype"] < 0
                assert ind.metadata["per_trait"][2]["phenotype"] > 0
            else:
                assert ind.metadata["per_trait"][1]["phenotype"] == 0
                assert ind.metadata["per_trait"][2]["phenotype"] == 0
            observations[(p, t)].append(
                (
                    ind.metadata["per_trait"][1]["phenotype"],
                    ind.metadata["per_trait"][2]["phenotype"],
                )
            )
        for k, v in mean_values.items():
            obs1 = np.mean(list(zip(*observations[k]))[0])
            obs2 = np.mean(list(zip(*observations[k]))[1])
            num_inds = len(observations[k])
            tol1 = 5 * np.sqrt(variances[k][0] / num_inds)
            tol2 = 5 * np.sqrt(variances[k][1] / num_inds)

            assert obs1 >= v[0] - tol1 and obs1 <= v[0] + tol1
            assert obs2 >= v[1] - tol2 and obs2 <= v[1] + tol2

        for k, v in variances.items():
            obs1 = np.var(list(zip(*observations[k]))[0])
            obs2 = np.var(list(zip(*observations[k]))[1])
            num_inds = len(observations[k])
            tol1 = 5 * np.sqrt(2 * variances[k][0] ** 2 / num_inds)
            tol2 = 5 * np.sqrt(2 * variances[k][1] ** 2 / num_inds)
            assert obs1 >= v[0] - tol1 and obs1 <= v[0] + tol1
            assert obs2 >= v[1] - tol2 and obs2 <= v[1] + tol2

        # Two environments should add
        tm = stdpopsim.TraitsModel(traits=self.traits)
        tm.add_environment(
            id="env1",
            trait_ids=["add1", "add2"],
            distribution_type="mvn",
            distribution_args=[np.array([0, 100]), np.eye(2) * np.array([0.5, 1])],
        )
        tm.add_environment(
            id="env2",
            trait_ids=["add1", "add2"],
            distribution_type="mvn",
            distribution_args=[np.array([-100, 0]), np.eye(2) * np.array([0.5, 99])],
        )

        ts = self.engine.simulate(
            self.demography, contig, samples=samples, traits_model=tm, seed=7
        )
        mean_values = {}
        variances = {}
        observations = {}
        for p, t in pop_time_pairs:
            mean_values[(p, t)] = (-100, 100)
            variances[(p, t)] = (1, 100)
            observations[(p, t)] = []
        for ind in ts.individuals():
            p = ["A", "B", "anc"][ind.metadata["subpopulation"]]
            t = ts.node(ind.nodes[0]).time
            assert ind.metadata["per_trait"][1]["phenotype"] < 0
            assert ind.metadata["per_trait"][2]["phenotype"] > 0
            observations[(p, t)].append(
                (
                    ind.metadata["per_trait"][1]["phenotype"],
                    ind.metadata["per_trait"][2]["phenotype"],
                )
            )
        for k, v in mean_values.items():
            obs1 = np.mean(list(zip(*observations[k]))[0])
            obs2 = np.mean(list(zip(*observations[k]))[1])
            num_inds = len(observations[k])
            tol1 = 5 * np.sqrt(variances[k][0] / num_inds)
            tol2 = 5 * np.sqrt(variances[k][1] / num_inds)

            assert obs1 >= v[0] - tol1 and obs1 <= v[0] + tol1
            assert obs2 >= v[1] - tol2 and obs2 <= v[1] + tol2

        for k, v in variances.items():
            obs1 = np.var(list(zip(*observations[k]))[0])
            obs2 = np.var(list(zip(*observations[k]))[1])
            num_inds = len(observations[k])
            tol1 = 5 * np.sqrt(2 * variances[k][0] ** 2 / num_inds)
            tol2 = 5 * np.sqrt(2 * variances[k][1] ** 2 / num_inds)
            assert obs1 >= v[0] - tol1 and obs1 <= v[0] + tol1
            assert obs2 >= v[1] - tol2 and obs2 <= v[1] + tol2

    def test_trait_transformation_threshold(self):
        L = 1e6  # used to be 100e6, making smaller for speed (TODO: still okay?)
        traits = [
            stdpopsim.Trait(
                id="add1", type="additive", transform="threshold", transform_args=[0]
            ),
            stdpopsim.Trait(
                id="add2", type="additive", transform="threshold", transform_args=[0]
            ),
            stdpopsim.Trait(
                id="mult",
                type="multiplicative",
                transform="threshold",
                transform_args=[0],
            ),
        ]
        tm = stdpopsim.TraitsModel(traits)
        mt1 = stdpopsim.MutationType(
            trait_ids=["add1", "add2"],
            distribution_type="mvn",
            distribution_args=[np.array([-1e-15, 1e-15]), 1e-34 * np.eye(2)],
        )
        mt2 = stdpopsim.MutationType(
            trait_ids=["mult"], distribution_type="e", distribution_args=[1]
        )
        contig = self.species.get_contig("chr1", left=0, right=L)
        dme = stdpopsim.DistributionOfMutationEffects(
            mutation_types=[mt1, mt2], proportions=[0.5, 0.5]
        )
        contig.add_dme(intervals=np.array([[0, L]]), DME=dme)

        # run 5 simulations to test really well
        for i in range(5):
            ts = self.engine.simulate(
                self.demography, contig, samples={"A": 100}, traits_model=tm, seed=7 + i
            )

            assert ts.metadata["SLiM"]["traits"][0]["name"] == "fitnessT"
            assert ts.metadata["SLiM"]["traits"][1]["name"] == "add1T"
            assert ts.metadata["SLiM"]["traits"][2]["name"] == "add2T"
            assert ts.metadata["SLiM"]["traits"][3]["name"] == "multT"

            add1_phenos = []
            add2_phenos = []
            mult_phenos = []
            for ind in ts.individuals():
                # no direct effects on fitness
                assert ind.metadata["per_trait"][0]["phenotype"] == 1.0
                add1_phenos.append(ind.metadata["per_trait"][1]["phenotype"])
                add2_phenos.append(ind.metadata["per_trait"][2]["phenotype"])
                mult_phenos.append(ind.metadata["per_trait"][3]["phenotype"])
            add1_phenos = np.array(add1_phenos)
            add2_phenos = np.array(add2_phenos)
            mult_phenos = np.array(mult_phenos)

            # probability of being 1 should be astronomically small because
            # mutations have huge negative effects
            assert np.all(add1_phenos == 0)

            assert np.mean(add2_phenos) == 1

            # probability of being 0 should be astronomically small because
            # mutations all have positive effects and the untransformed phenotype
            # is multiplicative
            assert np.all(mult_phenos == 1)

        # Now we'll vary the transform parameters
        traits = [
            stdpopsim.Trait(
                id="add1",
                type="additive",
                transform="threshold",
                transform_args=[-1],
            ),
            stdpopsim.Trait(
                id="add2", type="additive", transform="threshold", transform_args=[0]
            ),
            stdpopsim.Trait(
                id="mult",
                type="multiplicative",
                transform="threshold",
                transform_args=[2],
            ),
        ]
        tm = stdpopsim.TraitsModel(traits)
        tm.add_environment(
            id="env",
            trait_ids=["add1", "add2"],
            distribution_type="mvn",
            distribution_args=[np.zeros(2), np.eye(2)],
        )
        mt1 = stdpopsim.MutationType(
            trait_ids=["add1", "add2"],
            distribution_type="mvn",
            distribution_args=[np.array([0.0, 0.0]), 1e-20 * np.eye(2)],
        )
        mt2 = stdpopsim.MutationType(
            trait_ids=["mult"], distribution_type="e", distribution_args=[1e-40]
        )
        contig = self.species.get_contig("chr1", left=0, right=L)
        dme = stdpopsim.DistributionOfMutationEffects(
            mutation_types=[mt1, mt2], proportions=[0.5, 0.5]
        )
        contig.add_dme(intervals=np.array([[0, L]]), DME=dme)

        # run 5 simulations to test really well
        for i in range(5):
            ts = self.engine.simulate(
                self.demography, contig, samples={"A": 100}, traits_model=tm, seed=7 + i
            )

            assert ts.metadata["SLiM"]["traits"][0]["name"] == "fitnessT"
            assert ts.metadata["SLiM"]["traits"][1]["name"] == "add1T"
            assert ts.metadata["SLiM"]["traits"][2]["name"] == "add2T"
            assert ts.metadata["SLiM"]["traits"][3]["name"] == "multT"

            add1_phenos = []
            add2_phenos = []
            mult_phenos = []
            for ind in ts.individuals():
                # no direct effects on fitness
                assert ind.metadata["per_trait"][0]["phenotype"] == 1.0
                add1_phenos.append(ind.metadata["per_trait"][1]["phenotype"])
                add2_phenos.append(ind.metadata["per_trait"][2]["phenotype"])
                mult_phenos.append(ind.metadata["per_trait"][3]["phenotype"])
            add1_phenos = np.array(add1_phenos)
            add2_phenos = np.array(add2_phenos)
            mult_phenos = np.array(mult_phenos)
            # all of the raw genetic values for these two traits should be ~0,
            # but then the environment makes them i.i.d. N(0, 1), and they have
            # thresholds -1 and 0

            # should have an 0.8413447 success probability
            assert np.mean(add1_phenos) > 0.59
            assert np.all((add1_phenos == 0) + (add1_phenos == 1))

            # should have a 0.5 success probability
            assert np.mean(add2_phenos) > 0.25
            assert np.mean(add2_phenos) < 0.75
            assert np.all((add2_phenos == 0) + (add2_phenos == 1))

            # all the raw phenotypes should be ~1, but the threshold is 2
            assert np.all(mult_phenos == 0)

    def test_trait_transformation_liability(self):
        L = 10e6  # used to be 100e6, making smaller for speed (TODO: still okay?)
        traits = [
            stdpopsim.Trait(
                id="add1", type="additive", transform="liability", transform_args=[0, 1]
            ),
            stdpopsim.Trait(
                id="add2", type="additive", transform="liability", transform_args=[0, 1]
            ),
            stdpopsim.Trait(
                id="mult",
                type="multiplicative",
                transform="liability",
                transform_args=[0, 1],
            ),
        ]
        tm = stdpopsim.TraitsModel(traits)
        mt1 = stdpopsim.MutationType(
            trait_ids=["add1", "add2"],
            distribution_type="mvn",
            distribution_args=[np.array([-17.0, 0.0]), 1e-20 * np.eye(2)],
        )
        mt2 = stdpopsim.MutationType(
            trait_ids=["mult"], distribution_type="e", distribution_args=[1]
        )
        contig = self.species.get_contig("chr1", left=0, right=L)
        dme = stdpopsim.DistributionOfMutationEffects(
            mutation_types=[mt1, mt2], proportions=[0.5, 0.5]
        )
        contig.add_dme(intervals=np.array([[0, L]]), DME=dme)

        # run 5 simulations to test really well
        for i in range(5):
            ts = self.engine.simulate(
                self.demography, contig, samples={"A": 100}, traits_model=tm, seed=7 + i
            )

            assert ts.metadata["SLiM"]["traits"][0]["name"] == "fitnessT"
            assert ts.metadata["SLiM"]["traits"][1]["name"] == "add1T"
            assert ts.metadata["SLiM"]["traits"][2]["name"] == "add2T"
            assert ts.metadata["SLiM"]["traits"][3]["name"] == "multT"

            add1_phenos = []
            add2_phenos = []
            mult_phenos = []
            for ind in ts.individuals():
                # no direct effects on fitness
                assert ind.metadata["per_trait"][0]["phenotype"] == 1.0
                add1_phenos.append(ind.metadata["per_trait"][1]["phenotype"])
                add2_phenos.append(ind.metadata["per_trait"][2]["phenotype"])
                mult_phenos.append(ind.metadata["per_trait"][3]["phenotype"])
            add1_phenos = np.array(add1_phenos)
            add2_phenos = np.array(add2_phenos)
            mult_phenos = np.array(mult_phenos)

            # probability of being 1 should be astronomically small because
            # mutations have huge negative effects
            assert np.all(add1_phenos == 0)

            # These should be ~ 50/50 0 and 1 because mutations have tiny effects
            assert np.mean(add2_phenos) > 0.25
            assert np.mean(add2_phenos) < 0.75
            assert np.all((add2_phenos == 0) + (add2_phenos == 1))

            # probability of being 0 should be astronomically small because
            # mutations all have positive effects and the untransformed phenotype
            # is multiplicative
            assert np.all(mult_phenos == 1)

        # Now we'll vary the transform parameters
        traits = [
            stdpopsim.Trait(
                id="add1",
                type="additive",
                transform="liability",
                transform_args=[0, 1e-20],
            ),
            stdpopsim.Trait(
                id="add2", type="additive", transform="liability", transform_args=[1, 1]
            ),
            stdpopsim.Trait(
                id="mult",
                type="multiplicative",
                transform="liability",
                transform_args=[-1, 1],
            ),
        ]
        tm = stdpopsim.TraitsModel(traits)
        mt1 = stdpopsim.MutationType(
            trait_ids=["add1", "add2"],
            distribution_type="mvn",
            distribution_args=[np.array([-1.0, 0.0]), 1e-20 * np.eye(2)],
        )
        mt2 = stdpopsim.MutationType(
            trait_ids=["mult"], distribution_type="e", distribution_args=[1e-40]
        )
        contig = self.species.get_contig("chr1", left=0, right=L)
        dme = stdpopsim.DistributionOfMutationEffects(
            mutation_types=[mt1, mt2], proportions=[0.5, 0.5]
        )
        contig.add_dme(intervals=np.array([[0, L]]), DME=dme)

        # run 5 simulations to test really well
        for i in range(5):
            ts = self.engine.simulate(
                self.demography, contig, samples={"A": 100}, traits_model=tm, seed=7 + i
            )

            assert ts.metadata["SLiM"]["traits"][0]["name"] == "fitnessT"
            assert ts.metadata["SLiM"]["traits"][1]["name"] == "add1T"
            assert ts.metadata["SLiM"]["traits"][2]["name"] == "add2T"
            assert ts.metadata["SLiM"]["traits"][3]["name"] == "multT"

            add1_phenos = []
            add2_phenos = []
            mult_phenos = []
            for ind in ts.individuals():
                # no direct effects on fitness
                assert ind.metadata["per_trait"][0]["phenotype"] == 1.0
                add1_phenos.append(ind.metadata["per_trait"][1]["phenotype"])
                add2_phenos.append(ind.metadata["per_trait"][2]["phenotype"])
                mult_phenos.append(ind.metadata["per_trait"][3]["phenotype"])
            add1_phenos = np.array(add1_phenos)
            add2_phenos = np.array(add2_phenos)
            mult_phenos = np.array(mult_phenos)

            # These should be ~ 50/50 --- the mutations all have negative effects,
            # but the slope of the logistic transform is really, really shallow
            assert np.mean(add1_phenos) > 0.25
            assert np.mean(add1_phenos) < 0.75
            assert np.all((add1_phenos == 0) + (add1_phenos == 1))

            # These should have a mean of 0.27 for the parameters we chose assuming
            # that mutation effects are negligible
            assert np.mean(add2_phenos) > 0.02
            assert np.mean(add2_phenos) < 0.52
            assert np.all((add2_phenos == 0) + (add2_phenos == 1))

            # These should have a mean of 0.73 for the parameters we chose
            # assuming that the mutation effects are negligible
            assert np.mean(mult_phenos) > 0.48
            assert np.mean(mult_phenos) < 0.98

    def count_offspring(self, ts):
        num_offspring = {ind.metadata["pedigree_id"]: 0 for ind in ts.individuals()}
        for ind in ts.individuals():
            p1 = ind.metadata["pedigree_p1"]
            p2 = ind.metadata["pedigree_p2"]
            if p1 in num_offspring:
                num_offspring[p1] += 1
            if p2 in num_offspring:
                num_offspring[p2] += 1
        return num_offspring

    # in test_fitness, we check to make sure that fitness effects are applied
    # where and when we think they are being applied. All of those tests use
    # "gaussian" fitness functions.   Here we test to make sure that other
    # kinds of fitness functions have the function we think they have.
    def test_fitness_function_functions(self):
        # these are paired up in adjacent generations
        # so that we can estimate the fitness of
        # individuals based on the number of offspring they have
        samples = [
            msprime.SampleSet(100, "A", 0, 2),
            msprime.SampleSet(100, "A", 1, 2),
            msprime.SampleSet(100, "A", 28, 2),
            msprime.SampleSet(100, "A", 29, 2),
            msprime.SampleSet(50, "B", 0, 2),
            msprime.SampleSet(50, "B", 1, 2),
            msprime.SampleSet(50, "B", 28, 2),
            msprime.SampleSet(50, "B", 29, 2),
            msprime.SampleSet(20, "anc", 30, 2),
            msprime.SampleSet(20, "anc", 31, 2),
        ]

        contig = self.species.get_contig("chr1", left=0, right=100)

        tm = stdpopsim.TraitsModel(traits=self.traits)
        tm.add_fitness_function(
            id="fit1",
            trait_ids=["add1"],
            function_type="threshold",
            function_args=[0.5, 0, 1],
        )
        with pytest.raises(NotImplementedError, match="FitnessFunction function"):
            self.engine.simulate(
                self.demography, contig, samples=samples, traits_model=tm, seed=7
            )

    def test_fitness(self):
        # these are paired up in adjacent generations
        # so that we can estimate the fitness of
        # individuals based on the number of offspring they have
        samples = [
            msprime.SampleSet(100, "A", 0, 2),
            msprime.SampleSet(100, "A", 1, 2),
            msprime.SampleSet(100, "A", 28, 2),
            msprime.SampleSet(100, "A", 29, 2),
            msprime.SampleSet(50, "B", 0, 2),
            msprime.SampleSet(50, "B", 1, 2),
            msprime.SampleSet(50, "B", 28, 2),
            msprime.SampleSet(50, "B", 29, 2),
            msprime.SampleSet(20, "anc", 30, 2),
            msprime.SampleSet(20, "anc", 31, 2),
        ]

        # this will let us get about half of individuals having phenotype 1 and
        # half having phenotype 0 for each trait. We'll do this by having no
        # genetic component, and a symmetric environment. We can then count how
        # many offspring each individual has to get a rough estimate of
        # fitness.
        traits = [
            stdpopsim.Trait(
                id="add1", type="additive", transform="threshold", transform_args=[0]
            ),
            stdpopsim.Trait(
                id="add2", type="additive", transform="threshold", transform_args=[0]
            ),
        ]

        pop_time_pairs = [("A", 1), ("A", 29), ("B", 1), ("B", 29), ("anc", 31)]

        contig = self.species.get_contig("chr1", left=0, right=100)

        # First we will test a fitness function that applies everywhere and
        # always
        tm = stdpopsim.TraitsModel(traits=traits)
        # This will result in the following relative fitnesses
        # (0, 0) 1
        # (1, 0) 0.6065307
        # (0, 1) 0.1353353
        # (1, 1) 0.08208501
        # So expected number of offspring would be:
        # (0, 0) 4.386083
        # (1, 0) 2.660294
        # (0, 1) 0.5935918
        # (1, 1) 0.3600316
        tm.add_fitness_function(
            id="fit1",
            trait_ids=["add1", "add2"],
            function_type="gaussian",
            function_args=[np.array([0.0, 0.0]), np.eye(2) * np.array([1.0, 0.25])],
        )
        tm.add_environment(
            id="env1",
            trait_ids=["add1", "add2"],
            distribution_type="mvn",
            distribution_args=[np.array([0.0, 0.0]), np.eye(2)],
        )
        ts = self.engine.simulate(
            self.demography, contig, samples=samples, traits_model=tm, seed=7
        )
        num_offspring = self.count_offspring(ts)
        exp_offspring = {}
        obs_offspring = {}
        for p, t in pop_time_pairs:
            exp_offspring[(p, t)] = [4.386083, 2.660294, 0.5935918, 0.3600316]
            obs_offspring[(p, t)] = [[], [], [], []]
        for ind in ts.individuals():
            p = ["A", "B", "anc"][ind.metadata["subpopulation"]]
            t = ts.node(ind.nodes[0]).time
            if (p, t) not in pop_time_pairs:
                continue
            pid = ind.metadata["pedigree_id"]
            add1 = ind.metadata["per_trait"][1]["phenotype"]
            add2 = ind.metadata["per_trait"][2]["phenotype"]
            obs_offspring[(p, t)][round(add1 + 2 * add2)].append(num_offspring[pid])
        for k, v in exp_offspring.items():
            for i in range(4):
                obs = np.mean(obs_offspring[k][i])
                # Each one should be approximately Poisson
                tol = 5 * np.sqrt(v[i] / len(obs_offspring[k][i]))
                assert obs >= v[i] - tol and obs <= v[i] + tol

        # Now we'll do a population-specific one
        tm = stdpopsim.TraitsModel(traits=traits)
        # Same fitnesses as before, but we'll swap add2 and add1 to make sure
        # the order doesn't matter
        tm.add_fitness_function(
            id="fit1",
            trait_ids=["add2", "add1"],
            function_type="gaussian",
            function_args=[np.array([0.0, 0.0]), np.eye(2) * np.array([1.0, 0.25])],
            population_list=["B"],
        )
        tm.add_environment(
            id="env1",
            trait_ids=["add1", "add2"],
            distribution_type="mvn",
            distribution_args=[np.array([0.0, 0.0]), np.eye(2)],
        )
        ts = self.engine.simulate(
            self.demography, contig, samples=samples, traits_model=tm, seed=7
        )
        num_offspring = self.count_offspring(ts)
        exp_offspring = {}
        obs_offspring = {}
        for p, t in pop_time_pairs:
            if p == "B":
                exp_offspring[(p, t)] = [4.386083, 2.660294, 0.5935918, 0.3600316]
            else:
                exp_offspring[(p, t)] = [2.0, 2.0, 2.0, 2.0]
            obs_offspring[(p, t)] = [[], [], [], []]
        for ind in ts.individuals():
            p = ["A", "B", "anc"][ind.metadata["subpopulation"]]
            t = ts.node(ind.nodes[0]).time
            if (p, t) not in pop_time_pairs:
                continue
            pid = ind.metadata["pedigree_id"]
            add1 = ind.metadata["per_trait"][1]["phenotype"]
            add2 = ind.metadata["per_trait"][2]["phenotype"]
            # we have to swap add1 and add2 here
            obs_offspring[(p, t)][round(2 * add1 + add2)].append(num_offspring[pid])
        for k, v in exp_offspring.items():
            for i in range(4):
                obs = np.mean(obs_offspring[k][i])
                # Each one should be approximately Poisson
                tol = 5 * np.sqrt(v[i] / len(obs_offspring[k][i]))
                assert obs >= v[i] - tol and obs <= v[i] + tol

        # testing a time-specific fitness function
        tm = stdpopsim.TraitsModel(traits=traits)
        # This will result in the following relative fitnesses
        # (0, 0) 0.1353353
        # (1, 0) 0.08208501
        # (0, 1) 1
        # (1, 1) 0.6065307
        # So expected number of offspring would be:
        # (0, 0) 0.5935918
        # (1, 0) 0.3600316
        # (0, 1) 4.386083
        # (1, 1) 2.660294
        tm.add_fitness_function(
            id="fit1",
            trait_ids=["add1", "add2"],
            function_type="gaussian",
            function_args=[np.array([0.0, 1.0]), np.eye(2) * np.array([1.0, 0.25])],
            time_intervals=[[29, 30], [0, 1]],
        )
        tm.add_environment(
            id="env1",
            trait_ids=["add1", "add2"],
            distribution_type="mvn",
            distribution_args=[np.array([0.0, 0.0]), np.eye(2)],
        )
        ts = self.engine.simulate(
            self.demography, contig, samples=samples, traits_model=tm, seed=7
        )
        num_offspring = self.count_offspring(ts)
        exp_offspring = {}
        obs_offspring = {}
        for p, t in pop_time_pairs:
            if t == 29:
                exp_offspring[(p, t)] = [0.5935918, 0.3600316, 4.386083, 2.660294]
            else:
                exp_offspring[(p, t)] = [2, 2, 2, 2]
            obs_offspring[(p, t)] = [[], [], [], []]
        for ind in ts.individuals():
            p = ["A", "B", "anc"][ind.metadata["subpopulation"]]
            t = ts.node(ind.nodes[0]).time
            if (p, t) not in pop_time_pairs:
                continue
            pid = ind.metadata["pedigree_id"]
            add1 = ind.metadata["per_trait"][1]["phenotype"]
            add2 = ind.metadata["per_trait"][2]["phenotype"]
            obs_offspring[(p, t)][round(add1 + 2 * add2)].append(num_offspring[pid])
        for k, v in exp_offspring.items():
            for i in range(4):
                obs = np.mean(obs_offspring[k][i])
                # Each one should be approximately Poisson
                tol = 5 * np.sqrt(v[i] / len(obs_offspring[k][i]))
                assert obs >= v[i] - tol and obs <= v[i] + tol

        # test a population-specific, time-specific fitness function
        tm = stdpopsim.TraitsModel(traits=traits)
        # This will result in the following relative fitnesses
        # (0, 0) 1
        # (1, 0) 0.1353353
        # (0, 1) 1
        # (1, 1) 0.1353353
        # So expected number of offspring would be:
        # (0, 0) 3.523188
        # (1, 0) 0.4768117
        # (0, 1) 3.523188
        # (1, 1) 0.4768117
        tm.add_fitness_function(
            id="fit1",
            trait_ids=["add1"],
            function_type="gaussian",
            function_args=[np.array([0.0]), np.eye(1) * np.array([0.25])],
            population_list=["B"],
            time_intervals=[[0, 1], [29, 30]],
        )
        tm.add_environment(
            id="env1",
            trait_ids=["add1", "add2"],
            distribution_type="mvn",
            distribution_args=[np.array([0.0, 0.0]), np.eye(2)],
        )
        ts = self.engine.simulate(
            self.demography, contig, samples=samples, traits_model=tm, seed=7
        )
        num_offspring = self.count_offspring(ts)
        exp_offspring = {}
        obs_offspring = {}
        for p, t in pop_time_pairs:
            if p == "B" and t == 29:
                exp_offspring[(p, t)] = [3.523188, 0.4768117, 3.523188, 0.4768117]
            else:
                exp_offspring[(p, t)] = [2, 2, 2, 2]
            obs_offspring[(p, t)] = [[], [], [], []]
        for ind in ts.individuals():
            p = ["A", "B", "anc"][ind.metadata["subpopulation"]]
            t = ts.node(ind.nodes[0]).time
            if (p, t) not in pop_time_pairs:
                continue
            pid = ind.metadata["pedigree_id"]
            add1 = ind.metadata["per_trait"][1]["phenotype"]
            add2 = ind.metadata["per_trait"][2]["phenotype"]
            obs_offspring[(p, t)][round(add1 + 2 * add2)].append(num_offspring[pid])
        for k, v in exp_offspring.items():
            for i in range(4):
                obs = np.mean(obs_offspring[k][i])
                # Each one should be approximately Poisson
                tol = 5 * np.sqrt(v[i] / len(obs_offspring[k][i]))
                assert obs >= v[i] - tol and obs <= v[i] + tol

        # test two fitness functions (they should multiply)
        tm = stdpopsim.TraitsModel(traits=traits)
        # This will result in the following relative fitnesses
        # (0, 0) 0.1353353
        # (1, 0) 0.08208501
        # (0, 1) 1
        # (1, 1) 0.6065307
        # So expected number of offspring would be:
        # (0, 0) 0.5935918
        # (1, 0) 0.3600316
        # (0, 1) 4.386083
        # (1, 1) 2.660294
        tm.add_fitness_function(
            id="fit1",
            trait_ids=["add1"],
            function_type="gaussian",
            function_args=[np.array([0.0]), np.eye(1)],
        )
        tm.add_fitness_function(
            id="fit2",
            trait_ids=["add2"],
            function_type="gaussian",
            function_args=[np.array([1.0]), np.eye(1) * 0.25],
        )
        tm.add_environment(
            id="env1",
            trait_ids=["add1", "add2"],
            distribution_type="mvn",
            distribution_args=[np.array([0.0, 0.0]), np.eye(2)],
        )
        ts = self.engine.simulate(
            self.demography, contig, samples=samples, traits_model=tm, seed=7
        )
        num_offspring = self.count_offspring(ts)
        exp_offspring = {}
        obs_offspring = {}
        for p, t in pop_time_pairs:
            exp_offspring[(p, t)] = [0.5935918, 0.3600316, 4.386083, 2.660294]
            obs_offspring[(p, t)] = [[], [], [], []]
        for ind in ts.individuals():
            p = ["A", "B", "anc"][ind.metadata["subpopulation"]]
            t = ts.node(ind.nodes[0]).time
            if (p, t) not in pop_time_pairs:
                continue
            pid = ind.metadata["pedigree_id"]
            add1 = ind.metadata["per_trait"][1]["phenotype"]
            add2 = ind.metadata["per_trait"][2]["phenotype"]
            obs_offspring[(p, t)][round(add1 + 2 * add2)].append(num_offspring[pid])
        for k, v in exp_offspring.items():
            for i in range(4):
                obs = np.mean(obs_offspring[k][i])
                # Each one should be approximately Poisson
                tol = 5 * np.sqrt(v[i] / len(obs_offspring[k][i]))
                assert obs >= v[i] - tol and obs <= v[i] + tol

    def test_dme(self):
        # tests "mvn" for multivariate traits
        # tests "e" for univariate traits just to make sure that this works for
        # non-fitness univariate traits.  All other distributions for
        # univariate traits should be covered by DFE testing so here we are
        # just testing that having any univariate distribution for a trait other
        # than fitness works.
        tm = stdpopsim.TraitsModel(traits=self.traits)
        mt1 = stdpopsim.MutationType(
            trait_ids=["add1", "add2"],
            distribution_type="mvn",
            distribution_args=[-3 * np.ones(2), 0.01 * np.eye(2)],
        )
        mt2 = stdpopsim.MutationType(
            trait_ids=["mult"], distribution_type="e", distribution_args=[1]
        )
        contig = self.species.get_contig("chr1", left=0, right=100e6)
        dme = stdpopsim.DistributionOfMutationEffects(
            mutation_types=[mt1, mt2], proportions=[0.5, 0.5]
        )
        contig.add_dme(intervals=np.array([[0, 100e6]]), DME=dme)

        ts = self.engine.simulate(
            self.demography,
            contig,
            samples={"A": 3},
            traits_model=tm,
            seed=7,
        )
        assert ts.metadata["SLiM"]["traits"][0]["name"] == "fitnessT"
        assert ts.metadata["SLiM"]["traits"][1]["name"] == "add1T"
        assert ts.metadata["SLiM"]["traits"][2]["name"] == "add2T"
        assert ts.metadata["SLiM"]["traits"][3]["name"] == "multT"
        mt1_muts_add1 = []
        mt1_muts_add2 = []
        mt2_muts = []

        # make sure we have some mutations
        assert len(ts.metadata["SLiM_mutation_list"]) > 200

        for mut in ts.metadata["SLiM_mutation_list"]:
            # no direct effect on fitness
            assert mut["per_trait"][0]["effect_size"] == 0
            if mut["mutation_type"] == 1:
                assert mut["per_trait"][3]["effect_size"] == 0
                mt1_muts_add1.append(mut["per_trait"][1]["effect_size"])
                mt1_muts_add2.append(mut["per_trait"][2]["effect_size"])
            elif mut["mutation_type"] == 2:
                assert mut["per_trait"][1]["effect_size"] == 0
                assert mut["per_trait"][2]["effect_size"] == 0
                mt2_muts.append(mut["per_trait"][3]["effect_size"])
            else:
                assert False

        # These means should really not be 20 SDs away from the mean
        assert np.mean(mt1_muts_add1) > -5
        assert np.mean(mt1_muts_add1) < -1
        assert np.mean(mt1_muts_add2) > -5
        assert np.mean(mt1_muts_add2) < -1

        cov_matrix = np.cov(mt1_muts_add1, mt1_muts_add2)
        assert cov_matrix[0, 0] < 0.02
        assert cov_matrix[0, 0] > 0.002
        assert cov_matrix[0, 1] < 0.001
        assert cov_matrix[0, 1] > 0
        assert cov_matrix[1, 1] < 0.02
        assert cov_matrix[1, 1] > 0.002

        assert np.all(np.array(mt2_muts) > 0)
        assert np.mean(mt2_muts) < 1.75
        assert np.mean(mt2_muts) > 0.25
        assert np.var(mt2_muts) < 4
        assert np.var(mt2_muts) > 0.25

        # repeat but with correlated effects
        mt1 = stdpopsim.MutationType(
            trait_ids=["add1", "add2"],
            distribution_type="mvn",
            distribution_args=[
                np.array([17.0, -17.0]),
                0.009 * np.ones((2, 2)) + 0.001 * np.eye(2),
            ],
        )
        mt2 = stdpopsim.MutationType(
            trait_ids=["mult"], distribution_type="e", distribution_args=[1]
        )
        contig = self.species.get_contig("chr1", left=0, right=100e6)
        dme = stdpopsim.DistributionOfMutationEffects(
            mutation_types=[mt1, mt2], proportions=[0.5, 0.5]
        )
        contig.add_dme(intervals=np.array([[0, 100e6]]), DME=dme)

        ts = self.engine.simulate(
            self.demography,
            contig,
            samples={"A": 3},
            traits_model=tm,
            seed=7,
        )
        assert ts.metadata["SLiM"]["traits"][0]["name"] == "fitnessT"
        assert ts.metadata["SLiM"]["traits"][1]["name"] == "add1T"
        assert ts.metadata["SLiM"]["traits"][2]["name"] == "add2T"
        assert ts.metadata["SLiM"]["traits"][3]["name"] == "multT"
        mt1_muts_add1 = []
        mt1_muts_add2 = []
        mt2_muts = []

        assert len(ts.metadata["SLiM_mutation_list"]) > 200

        for mut in ts.metadata["SLiM_mutation_list"]:
            # no direct effect on fitness
            assert mut["per_trait"][0]["effect_size"] == 0
            if mut["mutation_type"] == 1:
                assert mut["per_trait"][3]["effect_size"] == 0
                mt1_muts_add1.append(mut["per_trait"][1]["effect_size"])
                mt1_muts_add2.append(mut["per_trait"][2]["effect_size"])
            elif mut["mutation_type"] == 2:
                assert mut["per_trait"][1]["effect_size"] == 0
                assert mut["per_trait"][2]["effect_size"] == 0
                mt2_muts.append(mut["per_trait"][3]["effect_size"])
            else:
                assert False

        assert np.mean(mt1_muts_add1) > 15
        assert np.mean(mt1_muts_add1) < 19
        assert np.mean(mt1_muts_add2) > -19
        assert np.mean(mt1_muts_add2) < -15

        cov_matrix = np.cov(mt1_muts_add1, mt1_muts_add2)
        assert cov_matrix[0, 0] < 0.02
        assert cov_matrix[0, 0] > 0.002
        assert np.corrcoef(mt1_muts_add1, mt1_muts_add2)[0, 1] > 0.8
        assert cov_matrix[1, 1] < 0.02
        assert cov_matrix[1, 1] > 0.002

        assert np.all(np.array(mt2_muts) > 0)
        assert np.mean(mt2_muts) < 1.75
        assert np.mean(mt2_muts) > 0.25
        assert np.var(mt2_muts) < 4
        assert np.var(mt2_muts) > 0.25
