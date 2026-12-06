import unittest
from pathlib import Path
from tempfile import TemporaryDirectory
import random
from unittest import mock
from bsbolt.Simulate.SetCyotsineMethylation import SetCytosineMethylation
from bsbolt.Simulate.SimulateMethylatedReads import SimulateMethylatedReads


class TestCGmapSimulationProfile(unittest.TestCase):
    """Regression tests for GitHub issue #159, CGmap / methylation reference import for read simulation"""

    def setUp(self):
        self.tmp = TemporaryDirectory()
        self.path = Path(self.tmp.name)
        self.reference = self.path / 'ref.fa'
        self.reference.write_text('>chr1\nACGTTCAGG\n')
        self.cgmap = self.path / 'profile.CGmap'
        self.cgmap.write_text('chr1\tC\t2\tCG\tCG\t0.46\t46\t100\n'
                              'chr1\tG\t3\tCG\tCG\t0.80\t8\t10\n'
                              'chr1\tC\t6\tCHG\tCA\t0.25\t1\t4\n')

    def tearDown(self):
        self.tmp.cleanup()

    def get_setter(self, sim_name='simulation', **kwargs):
        return SetCytosineMethylation(reference_file=str(self.reference),
                                      sim_dir=str(self.path / sim_name),
                                      **kwargs)

    def test_cgmap_profile_format(self):
        setter = self.get_setter(cgmap=str(self.cgmap))
        profile = setter.get_contig_methylation('chr1')
        self.assertEqual(profile['1'], (0, 0.46, 1))
        self.assertEqual(profile['2'], (1, 0.80, 1))
        self.assertEqual(profile['5'], (0, 0.25, 0))

    def test_cgmap_ch_filter(self):
        setter = self.get_setter(cgmap=str(self.cgmap), collect_ch_sites=False)
        profile = setter.get_contig_methylation('chr1')
        self.assertIn('1', profile)
        self.assertNotIn('5', profile)

    def test_methylation_reference_round_trip(self):
        self.get_setter(sim_name='first', cgmap=str(self.cgmap))
        setter = self.get_setter(sim_name='second', methylation_reference=str(self.path / 'first'))
        self.assertEqual(setter.get_contig_methylation('chr1')['1'], (0, 0.46, 1))

    def test_cgmap_probability_reaches_simulation(self):
        setter = self.get_setter(cgmap=str(self.cgmap))
        sim = SimulateMethylatedReads.__new__(SimulateMethylatedReads)
        sim.current_contig = 'chr1'
        sim.collect_sim_stats = False
        sim.contig_values = {}
        sim.contig_profile = setter.get_contig_methylation('chr1')
        with mock.patch.object(random, 'random', return_value=0.45):
            self.assertEqual(sim.set_base_methylation(1), (True, 1))
        with mock.patch.object(random, 'random', return_value=0.47):
            self.assertEqual(sim.set_base_methylation(1), (False, 1))


if __name__ == '__main__':
    unittest.main()
