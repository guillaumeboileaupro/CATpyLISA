import os
import shutil
import pandas as pd
from GalacticBinaries.Posterior import PosteriorAnalyzer


class TestPosteriorAnalyser:
    def setup_class(self):
        workdir = 'data/test'
        self.src_folder = f"{workdir}/Figures/Posteriors"
        injection_file = os.path.join(workdir, 'Full_SNR_reduce.csv')
        self.instance = PosteriorAnalyzer(workdir=workdir, src_folder=self.src_folder)
        self.npz_file_inj = pd.read_csv(injection_file)
        assert self.npz_file_inj is not None


    def teardown_class(self):
        if os.path.exists(self.src_folder):
            shutil.rmtree(self.src_folder)

    def test_observe_true(self):
        snr_criteria = self.npz_file_inj['SNR'] >= 7
        freq = self.npz_file_inj['Frequency'].to_numpy()
        amplitude = self.npz_file_inj['Amplitude'].to_numpy()
        res:list[bool] = self.instance.observe_true(freq=freq,amplitude=amplitude, snr_criteria=snr_criteria.to_numpy(), ampl_rate=7)
        assert res is not None

    def test_frequency_near(self):
        ar_freq = self.npz_file_inj['Frequency'].to_numpy()
        freq = 0.00638376
        res: list[bool] = self.instance.frequency_near(ar_freq=ar_freq, freq=freq)
        assert res is not None
        assert sum(res)==1
        assert res[2]