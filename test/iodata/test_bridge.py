import os
import numpy as np
from iodata.loader import OldSangriaBridgeGB, SangriaBridgeGB, L3SangriaBridge


class TestSangriaBridge:

    def test_load_old_sangria_sub_vs_l3(self):

        '''
        test apc submission catalog test (LDC2A sangria version vs L3 version)
        instance1 : cat build from sangria submission directly
        instance2 cat read from L3 data
        '''

        self.workdir='data/test'
        self.cat_filename = os.path.join('data/test/l3/old','ApcL2it_GalacticBinary.h5')
        self.inj_filename = os.path.join('data/test/l3/old','Injection_InjectionBinary.h5')
        self.team='apc-l2it'
        instance1 = OldSangriaBridgeGB(workdir=self.workdir, team=self.team,
                                       teamdir=os.path.join(self.workdir, self.team + '_old'), submitted_noise=False)
        instance2 = L3SangriaBridge(cat_filename=self.cat_filename)
        self._check_cross_results(instance1,instance2)

        '''
        test injection data (initial sangria version vs L3 version)
        instance1 : cat build from sangria submission directly
        instance2 cat read from L3 data
        '''
        self.team='inj'
        instance1 = OldSangriaBridgeGB(workdir=self.workdir, team=self.team,
                                       teamdir=os.path.join(self.workdir, self.team), submitted_noise=False)
        instance2 = L3SangriaBridge(cat_filename=self.inj_filename)
        self._check_cross_results(instance1, instance2)

    def test_load_new_sangria_sub_vs_l3(self):
        '''
        test apc submission catalog test (new sangria version vs L3 version)
        instance1 : cat build from sangria submission directly
        instance2 cat read from L3 data
        '''
        self.workdir='data/test'
        self.cat_filename = os.path.join('data/test/l3/new','ApcL2it_GalacticBinary.h5')
        self.inj_filename = os.path.join('data/test/l3/new','Injection_InjectionBinary.h5')
        self.team='apc-l2it'
        instance1 = SangriaBridgeGB(workdir=self.workdir, team=self.team, teamdir=os.path.join(self.workdir, self.team), submitted_noise=False)
        instance2 = L3SangriaBridge(cat_filename=self.cat_filename)
        self._check_cross_results(instance1,instance2,instance2)


    def _check_cross_results(self, instance1, instance2, n_elements=None):
        size = len(instance2.get_cat())
        np.testing.assert_almost_equal(instance1.get_cat()['Amplitude'],instance2.get_cat()['Amplitude'],decimal=4)