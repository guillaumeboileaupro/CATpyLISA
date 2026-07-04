import os
import shutil
from os.path import exists

from GalacticBinaries.gbeval import GBEval
from GalacticBinaries.Check_VGB import CheckVBFusion
from GalacticBinaries.Fusion import FusionProcessor
import pandas as pd

from iodata.loader import OldSangriaBridgeGB


class TestCheckVBFusion:

    def setup_class(self):
        workdir = 'data/test'
        teams = ["apc-l2it"]
        teamdir_old=os.path.join(workdir,'apc-l2it_old')
        src_folder = f'{workdir}/pic'
        fusion_folder= f'{workdir}/fusion'
        self.data_folder=os.path.join(workdir,"DATA_error_from_posterior")

        if not os.path.exists(self.data_folder):
            os.mkdir(self.data_folder)

        sangria_ldc2a_sub_inj = OldSangriaBridgeGB(workdir=workdir, team='inj',teamdir=teamdir_old)
        sangria_ldc2a_sub_apc_gb = OldSangriaBridgeGB(workdir=workdir, team=teams[0],teamdir=teamdir_old)

        gb_apc = GBEval(inj_bridge=sangria_ldc2a_sub_inj, cat_bridge=sangria_ldc2a_sub_apc_gb)
        #gb_apc.add_submission_snr()
        # build dfAPC : eqv to pd.read_csv(load_data_folder + 'APC_full.csv')
        fusion = FusionProcessor(workdir=workdir, src_folder=src_folder, fusion_folder=fusion_folder)
        dfAPC = fusion.load_catalog(filename='APC_full.csv',evaluator=gb_apc)
        fusion.load_catalog_injection(evaluator=gb_apc, filename="INJ_full.csv")
        GBs = [gb_apc]
        dfs = [dfAPC]
        GB_dict = {team: gb for team, gb in zip(teams, GBs)}
        df_dict = {team: df for team, df in zip(teams, dfs)}
        self.instance = CheckVBFusion(workdir=workdir,teams=teams,GB_dict=GB_dict, df_dict=df_dict, src_folder=src_folder)


    def test_load_vbg_data(self):
        res: pd.DataFrame = self.instance.load_vgb_data()
        assert len(res) == 36