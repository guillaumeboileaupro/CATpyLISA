import os

from GalacticBinaries.gbeval import GBEval
import numpy as np

from iodata.loader import OldSangriaBridgeGB


def S2forInj(Inj):
    """
    Convert injection data to a standardized dictionary format.

    Parameters:
    ----------
    Inj : dict
        Dictionary containing injection parameters.

    Returns:
    -------
    dict
        Standardized dictionary with relevant parameters.
    """
    return {
        'Amplitude': Inj['Amplitude'],
        'EclipticLatitude': Inj['EclipticLatitude'],
        'EclipticLongitude': Inj['EclipticLongitude'],
        'Frequency': Inj['Frequency'],
        'FrequencyDerivative': Inj['FrequencyDerivative'],
        'Inclination': Inj['Inclination'],
        'InitialPhase': Inj['InitialPhase'],
        'Polarization': Inj['Polarization'],
        'type': Inj['type'],
        'snr': Inj['snr']
    }

def S2forSub(Sub):
    """
    Convert submission data to a standardized dictionary format.

    Parameters:
    ----------
    Sub : dict
        Dictionary containing submission parameters.

    Returns:
    -------
    dict
        Standardized dictionary with relevant parameters.
    """
    return {
        'Amplitude': Sub['Amplitude'],
        'EclipticLatitude': Sub['EclipticLatitude'],
        'EclipticLongitude': Sub['EclipticLongitude'],
        'Frequency': Sub['Frequency'],
        'FrequencyDerivative': Sub['FrequencyDerivative'],
        'Inclination': Sub['Inclination'],
        'InitialPhase': Sub['InitialPhase'],
        'Polarization': Sub['Polarization'],
        'snr': Sub['snr']
    }

class TestGbEval:

    def setup_class(self):
        self.workdir = 'data/test'
        self.team= 'apc-l2it'
        teamdir_old = os.path.join(self.workdir, self.team+'_old')

        sangria_ldc2a_sub_inj = OldSangriaBridgeGB(workdir=self.workdir, team='inj', teamdir=teamdir_old)
        sangria_ldc2a_sub_apc_gb = OldSangriaBridgeGB(workdir=self.workdir, team=self.team, teamdir=teamdir_old)

        self.instance = GBEval(inj_bridge=sangria_ldc2a_sub_inj, cat_bridge=sangria_ldc2a_sub_apc_gb)

        assert self.instance.sub_cat is not None
        self.instance.match = self.instance.make_match()
        assert self.instance.match is not None

    def test_load_data(self):
        assert self.instance.sub_cat is not None
        assert self.instance.inj_cat is not None
        assert len(self.instance.sub_cat)==50

    '''
    test match between injection and apc submission(apc contains 50 first detections from submission)'
    '''
    def test_match_and_max_overlap(self):
        exp_match_indexes =[72, 868, 874, 1768, 2103, 2216, 2344, 2404, 2549,
                            3098, 3099, 3103, 3367, 3603, 4237, 5479, 5689, 6066, 6092,
                            6452, 6491, 6555, 6581, 6984, 7007, 7166, 7324, 7373, 7980,
                            8148, 8960, 9283, 9686, 9766, 9954, 10000, 10299, 10574,
                            10598, 10681, 10984, 11147, 11478, 11816, 11847, 12033,
                            12195, 12631, 12818, 13206, 13251, 13795]



        assert [u for u,v in self.instance.match.items() if len(v) > 0] == exp_match_indexes
        assert len(self.instance.match[72]) == 1
        assert self.instance.match[72][0][0] == 16
        np.testing.assert_almost_equal(self.instance.match[72][0][1],0.9996876242566886, decimal=6)
        max_olap = [np.array(v)[:,1].max() if len(v)>0 else 0 for k,v in self.instance.match.items()]
        np.testing.assert_almost_equal(max_olap[72], 0.9996876242566886, decimal=6)


    def test_compute_multimatch(self):
        res:np.array = self.instance.get_multimatch()
        assert res is not None
        assert res is not list


    def test_compute_scaled_error(self):
        pGB1 = S2forInj(self.instance.inj_cat[72])
        pGB2 = S2forSub(self.instance.sub_cat[16])
        res:np.array = self.instance.compute_scaled_error(s1=pGB1, s2=pGB2)
        assert res is not None
        np.testing.assert_almost_equal(res, 0.00062578, decimal=8)


    def test_partial_detection(self):
        index_detected =  [8968, 10347, 15713, 18668, 19254]
        res:np.array = self.instance.get_partial_detection()
        assert res is not None
        np.testing.assert_array_equal(list(res[:]['Index']), index_detected)


    def test_true_detection(self):
        res:np.array = self.instance.get_true_detection()
        assert res is not None
        assert len(res) == 47


    def test_compute_snr(self):
        res:float = self.instance.compute_snr(s=self.instance.sub_cat[0])
        np.testing.assert_almost_equal(res, 50.02, decimal=2)


    def test_single_detection(self):
        res0 = [3781, 16262, 8597, 12819, 1403, 16747, 4866, 3316, 20915,
        15303, 4874, 15797, 15423, 9562, 11013, 18143, 10210, 14130,
        14643, 17350, 4867, 10977, 12551, 1396, 6692, 3491, 21837,
        2798, 3696, 11257, 9603, 11509, 11593, 10306, 20231, 105,
        20830, 4007, 18998, 16883, 10154, 19934, 5296, 5659, 18714,
        17626, 16697]
        res1 = [4, 44, 30, 25, 24, 43, 9, 27, 17, 6, 33, 2, 1, 40, 18, 47, 38,
        20, 39, 34, 36, 3, 37, 0, 28, 31, 10, 48, 35, 7, 46, 11, 15, 32,
        45, 16, 29, 26, 41, 12, 19, 8, 5, 49, 23, 21, 22]

        res = self.instance.get_single_detection()
        assert len(res) == 2
        np.testing.assert_array_equal(list(res[0][:]['Index']), res0)
        np.testing.assert_array_equal(list(res[1][:]['index']), res1)