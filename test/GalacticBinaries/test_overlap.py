from GalacticBinaries.compute_overlap_statistics import OverlapEvaluator
import numpy as np

class TestOverlapEvaluator:
    def setup_method(self):
        self.workdir = 'data/test'
        self.teams= ['APC']
        self.instance = OverlapEvaluator(team_name=self.teams[0],workdir=self.workdir, submitted_noise=False)


    def test_compute_statistics(self):
        exp_olap=0.9267210181098849
        exp_mean_olap=0.8884111020679649
        exp_med_olap=0.8944025623827071
        exp_std_olap=0.040016086508836875
        exp_scalar=3.8783890820306635
        exp_mean_scalar=3.8088113818456115
        exp_std_scalar=0.08974599640135353
        exp_med_scalar=3.8192587528216952
        inj, sub = self.instance.gb_eval.get_single_detection()

        ## test 1 : no corresponding posterior
        res = self.instance.compute_statistics(sub, source_idx=0)
        assert res == {}
        ## valid posterior
        res = self.instance.compute_statistics(sub, source_idx=1)
        assert res is not None
        np.testing.assert_almost_equal(exp_scalar,res['scalar_i'], decimal=6)
        np.testing.assert_almost_equal(exp_med_scalar,res['Med_scalar'], decimal=6)
        np.testing.assert_almost_equal(exp_mean_scalar,res['Mean_scalar'], decimal=6)
        np.testing.assert_almost_equal(exp_std_scalar,res['Std_scalar'], decimal=6)
        np.testing.assert_almost_equal(exp_olap,res['olap_i'], decimal=6)
        np.testing.assert_almost_equal(exp_mean_olap,res['Mean_olap'], decimal=6)
        np.testing.assert_almost_equal(exp_med_olap,res['Med_olap'], decimal=6)
        np.testing.assert_almost_equal(exp_std_olap,res['Std_olap'], decimal=6)

