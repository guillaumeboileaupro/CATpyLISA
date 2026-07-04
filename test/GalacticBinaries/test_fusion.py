import os
import shutil
import h5py
import pandas as pd

from GalacticBinaries import GBEval
from GalacticBinaries.Fusion import FusionProcessor
from iodata.loader import OldSangriaBridgeGB


def create_sangria_test(sangria_fn):
    with h5py.File(sangria_fn,'r') as f:
        with h5py.File('data/test/sangriaTest.h5','w') as g:
            g.create_group('obs')
            g['obs'].create_dataset('tdi', data=f['obs/tdi'][:])

            for u, v in f['obs/tdi'].attrs.items():
                g['obs/tdi'].attrs[u]=v


class TestFusionProcessor:

    def setup_class(self):
        self.workdir = 'data/test'
        self.teams= ['apc-l2it','eth']
        self.src_folder = f'{self.workdir}/pic'
        self.fusion_folder= f'{self.workdir}/fusion'
        self.save_name='test'
        self.Nb_std=3

        if not os.path.exists(self.src_folder):
            os.mkdir(self.src_folder)

        if not os.path.exists(self.fusion_folder):
            os.mkdir(self.fusion_folder)
            os.makedirs(self.fusion_folder+'/Only/'+self.save_name+'/Data', exist_ok=True)

        sangria_ldc2a_sub_inj = OldSangriaBridgeGB(workdir=self.workdir, team='inj', teamdir=os.path.join(self.workdir,self.teams[0]+'_old'))
        sangria_ldc2a_sub_apc_gb = OldSangriaBridgeGB(workdir=self.workdir, team=self.teams[0], teamdir=os.path.join(self.workdir,self.teams[0]+'_old'))
        sangria_ldc2a_sub_eth_gb = OldSangriaBridgeGB(workdir=self.workdir, team=self.teams[1], teamdir=os.path.join(self.workdir,self.teams[1]+'_old'))

        self.instance = FusionProcessor(workdir=self.workdir, src_folder=self.src_folder, fusion_folder=self.fusion_folder)
        self.evaluator = GBEval(inj_bridge=sangria_ldc2a_sub_inj, cat_bridge=sangria_ldc2a_sub_apc_gb)
        self.evaluator_eth = GBEval(inj_bridge=sangria_ldc2a_sub_inj, cat_bridge=sangria_ldc2a_sub_eth_gb)

        if not os.path.exists(self.instance.load_data_folder):
            os.mkdir(self.instance.load_data_folder)


    def test_load_submission_catalog(self):
        res:pd.DataFrame = self.instance.load_catalog('sub.csv',self.evaluator)
        assert res is not None
        assert len(res)==50
        assert os.path.exists(os.path.join(self.instance.load_data_folder,'sub.csv') )


    def test_load_injection_catalog(self):
        res:pd.DataFrame= self.instance.load_catalog_injection('inj.csv',self.evaluator)
        assert res is not None
        assert len(res)==14069
        assert os.path.exists(os.path.join(self.instance.load_data_folder,'inj.csv') )


    def test_process_submission(self):
        res:pd.DataFrame = self.instance.process_submission(folder=self.fusion_folder, gbeval=self.evaluator, submission_name='APC')
        assert res is not None
        assert len(res)==50
        assert os.path.exists(os.path.join(self.fusion_folder, 'APC_full.csv'))


    def test_process_injection(self):
        res:dict = self.instance.process_injection(folder=self.workdir)
        assert res is not None
        assert len(res)==14069


    def test_compare_catalogs(self):
        params = ['Frequency', 'Amplitude']
        cat_apc:list = self.instance.process_submission(folder=self.fusion_folder, gbeval=self.evaluator,
                                                   submission_name='APC')
        cat_inj:list = self.instance.process_injection(folder=self.workdir)
        res:pd.Dataframe=self.instance.compare_catalogs(catalog1=pd.DataFrame(cat_apc),
                                                        catalog2=pd.DataFrame(cat_inj),
                                                        params=params,
                                                        nb_std=self.Nb_std)
        assert res is not None
        assert len(res)==26


    def test_compare_catalog_overlap(self):
        params=['Frequency','Amplitude']
        srcsave = self.fusion_folder + '/' + str(self.Nb_std) + 'STD/' + self.save_name+'/Data'
        os.makedirs(srcsave,exist_ok=True)
        cat_apc:list=self.instance.process_submission(folder=self.fusion_folder,gbeval=self.evaluator, submission_name='APC')
        cat_inj:list=self.instance.process_injection(folder=self.workdir)
        self.instance.compare_catalogs_overlap(
                catalogue_1=cat_apc,
                name_1='apc-l2it',
                gb1=self.evaluator,
                gb2=self.evaluator,
                catalogue_2=cat_inj,
                name_2='Injection',
                Params_set=params,
                Nb_std=self.Nb_std,
                save_name=self.save_name)

        assert os.path.exists(os.path.join(srcsave, 'Fre_Amp_apc-l2it_Injection.csv'))


    def test_compare_catalogs_overlap_only(self):
        params=['Frequency','Amplitude']
        cat_apc:list=self.instance.process_submission(folder=self.fusion_folder,gbeval=self.evaluator,submission_name='APC')
        cat_inj:list=self.instance.process_injection(folder=self.workdir)
        self.instance.compare_catalogs_overlap_Only(
                catalogue_1= cat_apc,
                name_1='apc-l2it',
                gb1=self.evaluator,
                catalogue_2=cat_inj,
                name_2='Injection',
                gb2=self.evaluator_eth,
                Params_set=params,
                save_name=self.save_name)
        assert os.path.exists(os.path.join(self.fusion_folder, 'Only/test/Data/Fre_Amp_apc-l2it_Injection.csv'))


    def test_compare_catalogs_overlap_only_combine(self):
        params=['Frequency','Amplitude']
        cat_apc:list= self.instance.process_submission(folder=self.fusion_folder, gbeval=self.evaluator, submission_name='APC')
        cat_eth:list = self.instance.process_submission(folder=self.fusion_folder, gbeval=self.evaluator, submission_name='ETH')
        cat_inj:list = self.instance.process_injection(folder=self.workdir)
        self.instance.compare_catalogs_overlap_Only(catalogue_1=cat_apc, name_1='apc-l2it', gb1=self.evaluator,
                                                    catalogue_2=cat_inj, name_2='Injection', gb2=self.evaluator_eth,
                                                    Params_set=params,
                                                    save_name=self.save_name)
        self.instance.compare_catalogs_overlap_Only_Combine(name_1='apc-l2it',
                                                            name_2='Injection',
                                                            catalogue_3=cat_eth,
                                                            gb1=self.evaluator,
                                                            gb3=self.evaluator,
                                                            name_3='ETH',
                                                            load_name=self.save_name,
                                                            save_name=self.save_name,
                                                            Params_set=params)
        assert os.path.exists(os.path.join(self.fusion_folder, 'Only/test/Data/Fre_Amp_apc-l2it_Injection_ETH.csv'))


    def test_compare_catalogs_overlap_combine(self):
        params = ['Frequency', 'Amplitude']
        srcsave = self.fusion_folder + '/' + str(self.Nb_std) + 'STD/' + self.save_name+'/Data'
        os.makedirs(srcsave,exist_ok=True)
        cat_apc:list = self.instance.process_submission(folder=self.fusion_folder, gbeval=self.evaluator,                                               submission_name='APC')
        cat_eth:list = self.instance.process_submission(folder=self.fusion_folder, gbeval=self.evaluator,                                                 submission_name='ETH')
        cat_inj:list = self.instance.process_injection(folder=self.workdir)
        self.instance.compare_catalogs_overlap( catalogue_1=cat_apc,
                                                name_1='apc-l2it',
                                                gb1=self.evaluator,
                                                catalogue_2=cat_inj,
                                                name_2='Injection',
                                                gb2=self.evaluator_eth,
                                                Params_set=params,
                                                save_name=self.save_name,
                                                Nb_std=self.Nb_std)
        self.instance.compare_catalogs_overlap_Combine( name_1='apc-l2it',
                                                        name_2='Injection',
                                                        catalogue_3=cat_eth,
                                                        gb1=self.evaluator,
                                                        gb3=self.evaluator,
                                                        name_3='ETH',
                                                        load_name=self.save_name,
                                                        save_name=self.save_name,
                                                        Params_set=params,
                                                        Nb_std=self.Nb_std)
        assert os.path.exists(os.path.join(srcsave, 'Fre_Amp_apc-l2it_Injection_ETH.csv'))