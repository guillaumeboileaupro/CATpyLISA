import os

from GalacticBinaries import GBEval
from GalacticBinaries.Convergence import ConvergenceAnalysis
import numpy as np

from iodata.loader import OldSangriaBridgeGB, L3SangriaBridge


def generate_data():
    np.random.seed(0)  # For reproducibility
    trace = np.random.normal(0, 1, 1000)
    data = [np.random.normal(0, 1, 1000) for _ in range(5)]
    posteriors = [np.random.normal(0, 1, 1000) for _ in range(8)]
    return trace, data, posteriors


class TestConvergence:
    '''
    def setup_class(self):
        workdir = '/home/ordenovic/lisa/submissions'
        self.teams = ['apc-l2it', 'inj']
        teamdir = os.path.join(workdir, self.teams[0] + '_old')

        testdir='data/test'
        l3path=os.path.join(testdir, 'l3/old')
        cat_filename = os.path.join(l3path, 'ApcL2it_GalacticBinary.h5')
        inj_filename = os.path.join(l3path, 'Injection_InjectionBinary.h5')

        sangria_ldc2a_sub_inj = OldSangriaBridgeGB(workdir=workdir, team=self.teams[1],
                                                   teamdir=teamdir, submitted_noise=False)
        sangria_ldc2a_sub_apc_gb = OldSangriaBridgeGB(workdir=workdir, team=self.teams[0],
                                                   teamdir=teamdir, submitted_noise=False)

        sangria_ldc2a_l3_apc_gb = L3SangriaBridge(cat_filename=cat_filename)
        sangria_ldc2a_l3_inj = L3SangriaBridge(cat_filename=inj_filename)

        self.gb_inst = GBEval(inj_bridge=sangria_ldc2a_sub_inj, cat_bridge=sangria_ldc2a_sub_apc_gb)
        self.trace, self.data, self.posterior = generate_data()
        self.savepath = os.path.join(testdir, 'save')
    '''

    def setup_class(self):
        self.workdir = 'data/test'
        self.savepath=os.path.join(self.workdir, 'save')

        if not os.path.exists(self.savepath):
            os.mkdir(self.savepath)

        self.teams= ['apc-l2it']
        #self.team = 'apc-l2it'
        self.teamdir = os.path.join(self.workdir, self.teams[0] + '_old')
        inj_bridge = OldSangriaBridgeGB(workdir=self.workdir, team='inj', teamdir=self.teamdir)
        cat_bridge = OldSangriaBridgeGB(workdir=self.workdir, team=self.teams[0], teamdir=self.teamdir)
        self.gbinst = GBEval(inj_bridge=inj_bridge, cat_bridge=cat_bridge)

        #self.gbinst = GBEval(workdir=self.workdir, team=self.teams[0],submitted_noise=False,version='old')
        self.instance = ConvergenceAnalysis(workdir=self.workdir)
        self.instance.gb_instances[self.teams[0]] = self.gbinst
        self.instance.set_window_size(50)
        self.instance.set_Nb_std(3)
        self.instance.set_Npart(10)
        self.trace,self.data,self.posterior=generate_data()

    def test_process_jumps(self):
        res : np.ndarray = self.instance.process_jumps(team_name=self.teams[0],gb_instance=self.gbinst,save_path=self.savepath)
        assert res is not None

    def test_missing_posteriors(self):
        missing_data = self.instance.check_missing_posteriors(team_name=self.teams[0], save_path=self.savepath)
        assert missing_data is not None
        expected=[4, 13, 14, 25, 27, 37, 42, 49]
        np.testing.assert_array_equal(expected,missing_data)

    def test_check_overlap(self):
        interval1=(1,0.2)
        interval2=(2,0.3)
        assert self.instance.check_overlap(interval1,interval2) is False
        interval2=(1.3,0.2)
        assert self.instance.check_overlap(interval1,interval2) is True

    def test_moving_cov(self):
        res:list[float]=self.instance.moving_covariance(self.data)
        assert res is not None
        assert len(res) == 951
        np.testing.assert_almost_equal(0.153,np.mean(res),decimal=3)

    def test_moving_variance(self):
        res:list[float]=self.instance.moving_variance(self.data)
        assert res is not None
        assert len(res) == 4950
        np.testing.assert_almost_equal(0.9557,np.mean(res),decimal=4)

    def test_check_consecutive_pairs(self):
        integer_list = [1, 3, 5, 7, 8, 10, 12, 13]
        consecutive_pairs_check:bool = self.instance.check_consecutive_pairs(integer_list)
        assert consecutive_pairs_check == False

    def test_check_consecutive_group(self):
        exp_res:list=['black', 'black', 'black', 'black', 'black', 'black', 'grey']
        integer_list:list=[1, 2, 3, 5, 6, 7, 9]
        consecutive_group_result = self.instance.check_consecutive_group(integer_list)
        assert exp_res == consecutive_group_result

    def test_check_convergence(self):
        res:bool = self.instance.check_convergence(self.trace)
        assert res == True

    def test_consecutive_pairs(self):
        integer_list = [1, 3, 5, 7, 8, 10, 12, 13]
        consecutive_pairs_check = self.instance.check_consecutive_pairs(integer_list)
        assert consecutive_pairs_check is False

    def test_consecutive_group(self):
        consecutive_group_result = self.instance.check_consecutive_group([1, 2, 3, 5, 6, 7, 9])
        assert consecutive_group_result is not None
        expected = ['black', 'black', 'black', 'black', 'black', 'black', 'grey']
        np.testing.assert_array_equal(expected, consecutive_group_result)


    def test_moving_std(self):
        res:np.array = self.instance.moving_std(self.trace)
        assert res is not None
        assert len(res) == 950
        np.testing.assert_almost_equal(0.9703,np.mean(res),decimal=4)


    def test_detect_changepoints_with_threshold(self):
        exp_res:np.array=np.array([301, 304, 305, 306, 383, 384, 385, 386, 387, 388, 389, 390, 391,
               392, 393, 394, 700, 701, 702, 703, 704, 705, 719, 938])
        res,moving=self.instance.detect_changepoints_with_threshold(self.trace)
        assert res is not None
        assert moving is not None
        assert len(res) == 24
        assert len(moving)==51
        np.testing.assert_array_equal(exp_res,res)
        np.testing.assert_almost_equal(0.2698, np.mean(moving), decimal=4)