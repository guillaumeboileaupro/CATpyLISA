import os.path

from GalacticBinaries import GBEval
from GalacticBinaries.residual import ResidualAnalyzer
from iodata.loader import OldSangriaBridgeGB


class TestResidualAnalyzer:
    def setup_class(self):
        self.workdir = 'data/test'
        self.sangria_path="LDC2_sangria_training_v2.h5"
        self.folder=os.path.join(self.workdir, 'Figures')
        self.team='apc-l2it'
        self.teamdir = os.path.join(self.workdir, self.team+'_old')
        inj_bridge = OldSangriaBridgeGB(workdir=self.workdir, team='inj', teamdir=self.teamdir)
        cat_bridge = OldSangriaBridgeGB(workdir=self.workdir, team=self.team, teamdir=self.teamdir)
        self.gb = GBEval(inj_bridge=inj_bridge, cat_bridge=cat_bridge)
        #self.gb = GBEval(workdir=self.workdir, team=self.team,submitted_noise=False,version='old')
        self.instance = ResidualAnalyzer(workdir=self.workdir, sangria_path=os.path.join(self.workdir,self.sangria_path), figure_folder=self.folder)
        self.instance.compute_sangria_components()

    def test_get_tem_residual_psd(self):
        res:dict = self.instance.get_team_residual_psd(team_name=self.team, gb=self.gb)
        assert res is not None
        assert len(res)==6
        size = 32769
        assert len(res['residual'])==size
        assert len(res['frequencies'])==size
        assert len(res['galaxy'])==size
        assert len(res['raw'])==size
        assert len(res['noise'])==100
        assert len(res['raw_T'])==size