import os
import shutil

from GalacticBinaries import GBEval
from GalacticBinaries.Prior import Prior
import numpy as np

from iodata.loader import OldSangriaBridgeGB


class TestPrior:
    def setup_class(self):
        self.workdir = 'data/test'
        team= 'apc-l2it'
        self.Freq = np.logspace(-3.7, -1.5, 1000)
        self.src_folder = f"{self.workdir}/Figures/Prior"

        teamdir_old = os.path.join(self.workdir, 'apc-l2it_old')

        if not os.path.exists(self.src_folder):
            os.makedirs(self.src_folder)

        sangria_ldc2a_sub_inj = OldSangriaBridgeGB(workdir=self.workdir, team='inj', teamdir=teamdir_old)
        sangria_ldc2a_sub_apc_gb = OldSangriaBridgeGB(workdir=self.workdir, team=team, teamdir=teamdir_old)



        self.instance = Prior(workdir=self.workdir, src_folder=self.src_folder)
        self.gb_submission = GBEval(inj_bridge=sangria_ldc2a_sub_inj, cat_bridge=sangria_ldc2a_sub_apc_gb)

        self.gb_length = len(self.gb_submission.sub_cat)
        self.submission_constants = {"apc-l2it": {"C_fdot_Lower": 1e-5,
                                             "C_fdot_Upper": 1.25e-6,
                                             "snr_threshold": 7,
                                             "fdot_slope_lower": 15 / 3,
                                             "fdot_slope_upper": 11 / 3}
                                    }

    def teardown_class(self):
        if os.path.exists(self.src_folder):
            shutil.rmtree(self.src_folder)

    def test_calculate_fdoubledot_and_noise(self):
        freq = self.gb_submission.sub_cat['Frequency']
        freq_derivative = self.gb_submission.sub_cat['FrequencyDerivative']
        res:dict = self.instance.calculate_fdoubledot_and_noise(freq, freq_derivative, self.gb_submission)
        assert res is not None
        assert len(res['fdoubledot']) == self.gb_length
        assert len(res['noise_spectrum']) == self.gb_length
        np.testing.assert_almost_equal(4.31e-25, res['fdoubledot'], 1e-27)
        np.testing.assert_almost_equal(1.97e-42, res['noise_spectrum'], 1e-44)

        amplitude = self.gb_submission.sub_cat['Amplitude']
        ecliptic_latitude = self.gb_submission.sub_cat['EclipticLatitude']
        inclination = self.gb_submission.sub_cat['Inclination']
        res2:dict = self.instance.calculate_snr_and_hc(amplitude, ecliptic_latitude, inclination, freq, res["noise_spectrum"])
        assert res2 is not None
        assert len(res2['SNR_t_phi']) == self.gb_length
        assert len(res2['hc']) == self.gb_length
        assert len(res2['SNR_t_phi_iota'])  == self.gb_length
        assert len(res2['SNR_t_phi_b']) == self.gb_length
        assert len(res2['SNR_t_phi_b_iota']) == self.gb_length
        np.testing.assert_almost_equal(16132, np.mean(res2['SNR_t_phi']), 1)
        np.testing.assert_almost_equal(1.38e-17, np.mean(res2['hc']), 1e-19)
        np.testing.assert_almost_equal(5197.7, np.mean(res2['SNR_t_phi_iota']), 0.1)
        np.testing.assert_almost_equal(37.67, np.mean(res2['SNR_t_phi_b']), 0.01)
        np.testing.assert_almost_equal(12.07, np.mean(res2['SNR_t_phi_b_iota']), 0.01)


    def test_evaluate_observability(self):
        res:dict = self.instance.evaluate_observability(
            gb=self.gb_submission,
            snr_threshold=self.submission_constants['apc-l2it']["snr_threshold"])
        assert res is not None
        assert len(res['SNR_criteria']) == len(self.gb_submission.inj_cat)
        assert len(res['Observable_criteria']) == len(self.gb_submission.inj_cat)
        assert sum(res['Observable_criteria']) == 7501
        assert sum(res['SNR_criteria']) == 8673


    def test_prior_fdot_bounds(self):
        freq = self.gb_submission.sub_cat['Frequency']
        freq_derivative = self.gb_submission.sub_cat['FrequencyDerivative']
        res:dict = self.instance.check_prior_fdot_bounds(
            Freq=self.Freq,
            freq=freq,
            freq_derivative=freq_derivative,
            team_constants=self.submission_constants['apc-l2it'])
        assert res is not None
        assert len(res['fdot_Lowerbound']) == self.gb_length
        assert len(res['fdot_Upperbound']) == self.gb_length
        assert len(res['fdot_Lowerbound_bound']) == 1000
        assert len(res['fdot_Upperbound_bound']) == 1000
        np.testing.assert_almost_equal(1.495e-15, np.mean(res['fdot_Lowerbound']), 1e-18)
        np.testing.assert_almost_equal(6.589e-15, np.mean(res['fdot_Lowerbound']), 1e-18)
        np.testing.assert_almost_equal(1.263e-14, np.mean(res['fdot_Lowerbound_bound']), 1e-17)
        np.testing.assert_almost_equal(2.145e-13, np.mean(res['fdot_Upperbound_bound']), 1e-16)
        assert sum(res['Masks']['Mask_prior_fdot_low']) == self.gb_length
        assert sum(res['Masks']['Mask_prior_fdot_up']) == self.gb_length
        assert sum(res['Masks']['Mask_prior_fdot']) == self.gb_length
        assert sum(res['Masks']['invers_Mask_prior_fdot']) == 0