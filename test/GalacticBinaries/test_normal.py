import shutil

import numpy as np
from GalacticBinaries import GBEval
#from GalacticBinaries.Normal import NormalTestProcessor
import os

from GalacticBinaries.Normal_Test import NormalTestProcessor
from iodata.loader import OldSangriaBridgeGB


class TestNormal:

    def setup_class(self):
        workdir='data/test'
        self.src_folder=os.path.join(workdir,'Fig')
        self.load_data_folder=os.path.join(workdir,'posteriors')
        os.makedirs(self.src_folder, exist_ok=True)
        os.makedirs(self.load_data_folder, exist_ok=True)
        team = "apc-l2it"
        teamdir_old = os.path.join(workdir, 'apc-l2it_old')

        sangria_ldc2a_sub_inj = OldSangriaBridgeGB(workdir=workdir, team='inj', teamdir=teamdir_old)
        sangria_ldc2a_sub_apc_gb = OldSangriaBridgeGB(workdir=workdir, team=team, teamdir=teamdir_old)

        self.gb = GBEval(inj_bridge=sangria_ldc2a_sub_inj, cat_bridge=sangria_ldc2a_sub_apc_gb)
        self.instance = NormalTestProcessor(workdir=workdir,src_folder=self.src_folder,load_data_folder=self.load_data_folder)

    def teardown_class(self):
        shutil.rmtree(self.src_folder)
        shutil.rmtree(self.load_data_folder)

    def test_shapiro_wilk(self):
        exp_res = [0.978,1.24e-34]
        res:(list,list) = self.instance.shapiro_wilk(gb=self.gb, params=["Frequency"], index=0)
        assert res is not None
        assert len(res[0])==1
        assert len(res[1])==1
        np.testing.assert_almost_equal(exp_res[0],res[0][0],decimal=3)
        np.testing.assert_almost_equal(exp_res[1]*1e34,res[1][0]*1e34,decimal=2)

    def test_agostino_pearson(self):
        exp_res=[364.9,5.765e-80]
        res:(list,list) = self.instance.agostino_pearson(gb=self.gb, params=["Frequency"],index=0)
        assert res is not None
        assert len(res[0]) == 1
        assert len(res[1]) == 1
        np.testing.assert_almost_equal(exp_res[0], res[0][0], decimal=1)
        np.testing.assert_almost_equal(exp_res[1] * 1e80, res[1][0] * 1e80, decimal=2)

    def test_kolgomorov_smirnof(self):
        exp_res = [0.504, 0.0]
        res: (list, list) = self.instance.kolmogorov_smirnov(gb=self.gb, params=["Frequency"], index=0)
        assert res is not None
        assert len(res[0]) == 1
        assert len(res[1]) == 1
        np.testing.assert_almost_equal(exp_res[0], res[0][0], decimal=3)
        np.testing.assert_almost_equal(exp_res[1], res[1][0], decimal=2)




