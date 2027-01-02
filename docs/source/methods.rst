Methods
=======

This page states the mathematics implemented in CATpyLISA, with units and
assumptions, as the code computes it (CAT-14). Each section names the function
that implements it. Behaviour that differs from what a name or docstring
suggests is flagged as a **known defect**. Those defects are recorded in
``tests/scientific/cases.py`` (``KNOWN_DEFECTS``) and are not fixed: a fix
changes scientific results and needs an owner decision.

.. contents::
   :local:
   :depth: 1


Catalogues and units
--------------------

A catalogue is a table with one row per source. Each parameter :math:`p`
has a point estimate and a 1-σ error ``Error_<p>``, in the unit of :math:`p`.

Galactic binaries (GB):

========================  =====================================================
Column                    Meaning and unit
========================  =====================================================
``Frequency``             gravitational-wave frequency :math:`f_0`, Hz
``fdot``                  frequency derivative :math:`\dot f`, Hz s\ :sup:`-1`
``Amplitude``             strain amplitude :math:`\mathcal{A}`, dimensionless
``lat``, ``lon``          ecliptic latitude :math:`\beta` and longitude :math:`\lambda`, rad
``iota``                  inclination :math:`\iota`, rad
``phi``                   initial phase :math:`\phi_0`, rad
``Pol``                   polarisation :math:`\psi`, rad
``SNR``                   signal-to-noise ratio, dimensionless
========================  =====================================================

The waveform generator uses the LDC names ``FrequencyDerivative``,
``EclipticLatitude``, ``EclipticLongitude``, ``Inclination``, ``InitialPhase``
and ``Polarization``.

Massive black hole binaries (MBHB):

====================  =========================================================
Column                Meaning and unit
====================  =========================================================
``Deltat``            coalescence time offset, s
``dist``              luminosity distance, Mpc
``beta``, ``lambda``  ecliptic latitude and longitude, rad
``inc``               inclination, rad
``m1``, ``m2``        component masses, solar masses (detector frame)
``phi``, ``psi``      phase and polarisation, rad
``chi1``, ``chi2``    aligned dimensionless spins (the plot labels say "rad";
                      they are dimensionless)
``SNR``               signal-to-noise ratio, dimensionless
====================  =========================================================

``catpylisa.synthetic`` generates seeded catalogues with these columns (CAT-12).


GB waveforms and noise
----------------------

*Implementation:* ``catpylisa.gb.gbeval.GBEval``.

GB signals are generated in the frequency domain with the FastGB algorithm
[CornishLittenberg2007]_, through ``ldc.waveform.fastGB.FastGB``. For the teams
``eth``, ``Gee-moo`` and the new ``apc-l2it`` submissions, VFastGB is used
instead (see known defects below). ``get_fd_tdixyz`` returns the TDI channels
:math:`X, Y, Z`, which are combined into the noise-orthogonal channels
:math:`A, E, T` [Prince2002]_ by ``ldc.common.series.XYZ2AET``. The waveform is
evaluated with ``oversample=2``.

The one-sided noise power spectral density :math:`S_A(f)` of channel :math:`A`
(:math:`E` has the same) comes from ``ldc.lisa.noise.AnalyticNoise`` with model
``"sangria"`` and the galactic confusion foreground (``wd=1``). With
``submitted_noise=True`` a team's own noise model or noise file is used
instead (``load_noise``).

**Assumption.** The :math:`T` channel is ignored everywhere. A GB signal
occupies a narrow band, so over its support the noise is taken as constant:

.. math::

   \bar S = \frac{1}{K_1}\sum_{k\in\mathcal{K}_1} S_A(f_k),

the mean of :math:`S_A` over the :math:`K_1` frequency bins
:math:`\mathcal{K}_1` of the *first* signal.


Signal-to-noise ratio
---------------------

*Implementation:* ``GBEval.compute_snr`` and ``get_light_gb_injection``.

.. math::

   \rho = \sqrt{\rho_A^2 + \rho_E^2},

where :math:`\rho_A^2` and :math:`\rho_E^2` are computed by
``ldc.common.tools.compute_tdi_snr`` with ``AET=True, ignore_T=True`` against
:math:`S_A(f)`. If a submission already provides ``snr`` or ``SNR``, that value
is used and nothing is recomputed.


Average signal-to-noise ratio
-----------------------------

*Implementation:* ``average_snr`` in ``gb/Prior.py``, used by ``Prior.Amp_SNR``,
``Prior.SNR_Amp`` and ``Visualizer.Amp_SNR``. It gives the amplitude limits of
the plots without computing waveforms.

With :math:`x = f/f_*` and :math:`f_* = c/2\pi L`,

.. math::

   \bar\rho = 4.8\,\mathcal{A}\,x\sin x\,\sqrt{\frac{T}{S_A(f)\,(1+0.6x^2)}}.

This is the root mean square over sky position, polarization and inclination,
for the channels A and E together. It follows from three steps:

* in the long-wavelength limit, a first-generation channel X has the power
  :math:`16x^2\sin^2 x` times that of the strain seen by one pair of arms. A and
  E together carry three times this power;
* the average over the sky of the squared response of two arms at 60° is 3/20,
  and the average over the inclination of
  :math:`(1+\cos^2\iota)^2 + 4\cos^2\iota` is 16/5. The product
  :math:`48 \times 3/20 \times 16/5` is :math:`4.8^2`;
* the factor :math:`1/(1+0.6x^2)` is the fit of [Robson2019]_ to the loss of
  response at high frequency.

:math:`S_A` is the density in fractional frequency given by ``GBEval.noise``.
A noise density in strain must not be used here.
``SangriaAnalysis.SNR_Amp`` gives the same average from its strain amplitude
density ``SA``, as :math:`\bar\rho = \mathcal{A}\sqrt{6.4\,T}/` ``SA``, where 6.4 is
:math:`2 \times 16/5`. It contains the instrumental noise only, without the
galactic foreground. Between 0.5 and 30 mHz, the
formula agrees with the root mean square of FastGB waveforms to 6 %. A single
source differs mainly through its inclination, by a factor of about 0.56 (edge-on)
to 1.58 (face-on).


Overlap
-------

*Implementation:* ``GBEval.compute_overlap`` (GB). ``MBHBEval.compute_overlap``
follows the same construction with the same constant :math:`\bar S`, but
requires identical frequency grids for the two signals.

For two templates :math:`h_1, h_2` with discrete Fourier coefficients
:math:`A_{i,k}, E_{i,k}`, the code aligns the two frequency grids on their
common bins :math:`\mathcal{K}_{12}` (using each series' ``kmin``) and defines

.. math::

   \langle h_1, h_2\rangle = \frac{1}{\bar S}\sum_{k\in\mathcal{K}_{12}}
       \operatorname{Re}\!\left[A_{1,k}A_{2,k}^{*} + E_{1,k}E_{2,k}^{*}\right],
   \qquad
   n_i = \frac{1}{\bar S}\sum_{k\in\mathcal{K}_i}\left(|A_{i,k}|^2 + |E_{i,k}|^2\right),

.. math::

   \mathcal{O}(h_1,h_2) = \frac{\left|\langle h_1, h_2\rangle\right|}{\sqrt{n_1 n_2}} .

Properties and assumptions:

* :math:`0 \le \mathcal{O} \le 1` and :math:`\mathcal{O}(h,h)=1`. Both are checked in the CAT-06 baselines.
* The usual factor :math:`4\,\Delta f` of the noise-weighted inner product cancels in the ratio.
* :math:`\bar S` is computed on the frequencies of :math:`h_1` only, so :math:`\mathcal{O}` is not exactly symmetric when the two signals sit in different bands. In practice they share a band, because candidates are pre-selected by frequency.
* The absolute value makes an anti-correlated pair (phase shifted by π) count as a perfect overlap.
* There is no maximisation over phase or time: this is an overlap at fixed parameters, not a match.
* If the two grids share no bin, :math:`\mathcal{O}=0`.


Scaled error
------------

*Implementation:* ``GBEval.compute_scaled_error``.

With the same quantities,

.. math::

   \mathcal{D}(h_1,h_2) = \frac{\left|n_1 + n_2 - 2\langle h_1,h_2\rangle\right|}{\sqrt{n_1 n_2}} .

When both signals cover the same bins, this is
:math:`\|h_1-h_2\|^2/(\|h_1\|\,\|h_2\|)`. It is a distance: 0 for identical
templates and larger for worse agreement. The overlap is a similarity.


Injection-to-submission matching
--------------------------------

*Implementation:* ``GBEval.make_match``.

For each injected source :math:`s` (from the Sangria training data
``LDC2_sangria_training_v2.h5``, with an SNR cut), the submitted sources whose
frequency lies within :math:`\pm 10^{-5}` Hz of :math:`f_0(s)` are candidates.
Every candidate with :math:`\mathcal{O} > \theta` (default :math:`\theta=0.1`)
is recorded with its overlap. The detection categories (``get_true_detection``,
``get_spurious_detection``, ``get_missing``, ...) are thresholds on these
overlaps (default 0.9 for a true detection, 0.1 for a missing source).


GB catalogue fusion
-------------------

*Implementation:* ``catpylisa.gb.Fusion.FusionProcessor.compare_catalogs_overlap``,
called by ``main_fusion.py``.

**1. Interval matching.** Source :math:`i` of catalogue 1 and source :math:`j` of
catalogue 2 are *compatible* at :math:`N` standard deviations for a parameter
set :math:`P` if, for every :math:`p\in P`, the intervals
:math:`[x_p \pm N\sigma_p]` intersect (``check_overlap``):

.. math::

   x^{(1)}_p + N\sigma^{(1)}_p \ \ge\ x^{(2)}_p - N\sigma^{(2)}_p
   \quad\text{and}\quad
   x^{(2)}_p + N\sigma^{(2)}_p \ \ge\ x^{(1)}_p - N\sigma^{(1)}_p .

By default ``main_fusion.py`` runs it for :math:`N \in \{5, 3, 2, 1\}` and the
parameter sets ``['Frequency']`` and ``['Frequency', 'Amplitude']``. Both can be
changed through workflow overrides (``nstd_values``, ``std_param_sets``).
Angles are compared as plain numbers, with no wrap-around at :math:`2\pi`.

**2. Overlap selection.** Among the compatible :math:`j`, the one with the
largest overlap :math:`\mathcal{O}` (computed with the waveform model of
catalogue 1) is kept if :math:`\mathcal{O} \ge \theta`, default :math:`\theta = 0.1`.

**3. Combination** (``Mean_STD_Cat``). The fused entry takes, for each parameter,

.. math::

   \hat x_p = \tfrac12\left(x^{(1)}_p + x^{(2)}_p\right), \qquad
   \hat\sigma_p = \sqrt{\frac{\left(\sigma^{(1)}_p\right)^2 + \left(\sigma^{(2)}_p\right)^2}{2}}
   \quad(\texttt{STD12}),

and :math:`\widehat{\mathrm{SNR}}` is the mean of the two SNRs.

:math:`\hat\sigma_p` is the root mean square of the two errors. It is **not**
the error of the mean of two independent estimates, which would be
:math:`\tfrac12\sqrt{\sigma_1^2+\sigma_2^2}`, nor an inverse-variance weighted
combination. It assumes the two catalogues measured the same source with
comparable, *fully correlated* data (they analyse the same LDC dataset), so it
keeps the typical error rather than shrinking it.

The entry also stores ``upperlimit_<p>`` :math:`=\max(x_1-\sigma_1, x_2-\sigma_2)`
and ``lowerlimit_<p>`` :math:`=\max(x_1+\sigma_1, x_2+\sigma_2)`. **Known
defect** (``gb_limits_naming``): these are the lower edge of the intersection
and the upper edge of the union, and the names are swapped relative to their
meaning. The MBHB functions of the same name compute something else (below).

**4. De-duplication** (``delatedmultiple``). When several catalogue-1 sources
selected the same catalogue-2 source, only the row with the largest
``Overlap_1_2`` is kept. **Known defect** (``gb_dedup_skips_large_index``, found
in CAT-14): the loop runs over row positions and looks them up as catalogue-2
index values, so a duplicated catalogue-2 index that is greater than or equal to
the number of fused rows is never de-duplicated.

**5. Three-catalogue fusion** (``compare_catalogs_overlap_Combine``) repeats
steps 1–4 between the fused catalogue 1+2 and catalogue 3. During
de-duplication (level ``12_3``), when all candidate ``Overlap_12_3`` values are
0, the choice falls back to ``Overlap_1_2``.


MBHB catalogue fusion
---------------------

*Implementation:* ``catpylisa.mbhb.mbhbCatalogFusion.MBHBCatalogProcessor``.

* Matching: the same interval test as for GBs (``compare_catalogs_overlap``,
  :math:`N\sigma`). Alternatively, ``compare_catalogs_overlap_day`` uses a fixed
  window of one day (:math:`86\,400` s) on ``Deltat`` instead of the
  errors. The best candidate is then chosen by overlap, with threshold
  :math:`\theta=0.1`.
* Combination (``process_mean_std_catalog``): means and
  ``combine_errors`` :math:`=\sqrt{(\sigma_1^2+\sigma_2^2)/2}`, as for GBs. The
  SNR is the mean, or the first catalogue's SNR when the second is the injection.
* Limits: ``upper_limit`` :math:`=\max(x_1+\sigma_1, x_2+\sigma_2)` and
  ``lower_limit`` :math:`=\min(x_1-\sigma_1, x_2-\sigma_2)`, the edges of the
  union of the 1σ intervals.
* Chirp mass (``chirp_mass``), in the mass unit of the inputs:

  .. math::

     \mathcal{M} = \frac{(m_1 m_2)^{3/5}}{(m_1+m_2)^{1/5}} .


Normality of posteriors
-----------------------

*Implementation:* ``catpylisa.gb.Normal_Test.NormalTestProcessor``.

For each submitted source, the posterior samples of each of the eight GB
parameters are tested with:

* Shapiro–Wilk, ``scipy.stats.shapiro`` [ShapiroWilk1965]_;
* D'Agostino–Pearson :math:`K^2`, ``scipy.stats.normaltest`` [DAgostinoPearson1973]_;
* Kolmogorov–Smirnov against the **standard** normal,
  ``scipy.stats.kstest(samples, 'norm')`` [Kolmogorov1933]_.

The samples are those returned by ``GBEval.get_pdf``, and ``Normal_Test`` does
not standardise them before ``kstest``. A
posterior with a mean far from 0 or a width far from 1 (for example a frequency
in Hz) is therefore rejected whatever its shape: this p-value measures distance
to :math:`\mathcal{N}(0,1)`, not Gaussianity. The statistics and p-values are
stored as ``Shapiro_stats_<p>``, ``Agostino_pvalue_<p>``, ... in
``<TEAM>_full.csv``. The usual rejection level in the plots is :math:`p<0.05`.


Gaussian-mixture description of parameter distributions
-------------------------------------------------------

*Implementation:* ``catpylisa.gb.GMM.GMManalyse.gmm_data``.

The one-dimensional sample is fitted by Gaussian mixtures with
:math:`k = 1,\dots,K` components (default :math:`K=20`), using
``sklearn.mixture.GaussianMixture`` (EM [Dempster1977]_, ``max_iter=500``,
``reg_covar=1e-5``) [Pedregosa2011]_. The model with the lowest Bayesian
information criterion [Schwarz1978]_ is kept:

.. math::

   \mathrm{BIC}_k = -2\ln\hat L_k + d_k \ln n, \qquad d_k = 3k-1 .

(The variable is named ``aic`` in the code, but ``bic`` is what is computed.)
The plotted density is scaled to the area of a 35-bin normalised histogram.
``transform_data`` takes :math:`\log_{10}` of ``Amplitude`` and of
:math:`|\dot f|` before fitting.

Quartiles (``show_results``) are Tukey's hinges [Tukey1977]_: the medians of
the lower half, the whole sample and the upper half of the **sorted** sample.
They can differ slightly from ``numpy.percentile``.

**Reproducibility.** ``GaussianMixture`` is created without ``random_state``.
Results depend on the global numpy seed; the CAT-06 baseline sets it with
``np.random.seed(12345)``.


Sky maps
--------

*Implementation:* ``catpylisa.gb.Map_Sky.MapSky.generate_healpy_map_with_zones``.

Despite the function name, no HEALPix pixelisation is used: ``healpy`` is
imported but not called. Positions are converted from ecliptic to galactic
coordinates with ``astropy`` and drawn in an Aitoff projection, coloured by
:math:`\log_{10}\mathcal{A}`. Each error ellipse has width and height equal to
the ecliptic error multiplied by the ratio of the galactic to the ecliptic
coordinate (``err_gal = |err_ecl * gal / ecl|``). This is a display heuristic,
not a propagation of errors through the coordinate rotation, and it diverges
when an ecliptic coordinate is close to 0. This is visualisation only: no
quantity used by the fusion comes from it.


Known defects affecting methods
-------------------------------

Recorded in ``KNOWN_DEFECTS`` and in ``tests/scientific/baselines/manifest.json``;
each is covered by a test of the current behaviour or by a baseline:

* ``vfastgb_overlap_typeerror``: the overlap raises ``TypeError`` on the VFastGB path (teams ``eth``, ``Gee-moo``, ``apc-l2it`` new).
* ``gb_dedup_skips_large_index``: GB de-duplication misses duplicated large catalogue-2 indices.
* ``gb_limits_naming``: GB limit names swapped; GB and MBHB limits differ.
* ``gb_compare_catalogs_keyerror``: unused ``Fusion.compare_catalogs`` fails on any match.
* ``gb_make_match_stefan_inverted``: unused ``make_match_stefan`` keeps the poor matches.

Noted on this page, without a test:

* the overlap normalises with the noise of the first signal only;
* the absolute value in the overlap counts an anti-correlated pair as a perfect overlap;
* the Kolmogorov–Smirnov test is run against :math:`\mathcal{N}(0,1)` on unstandardised samples;
* angles are compared without wrap-around;
* the sky-map error ellipses use a heuristic scaling, and ``healpy`` is imported but unused.


References
----------

.. [CornishLittenberg2007] N. J. Cornish and T. B. Littenberg, "Tests of Bayesian
   model selection techniques for gravitational wave astronomy",
   *Phys. Rev. D* **76**, 083006 (2007).
.. [Prince2002] T. A. Prince, M. Tinto, S. L. Larson and J. W. Armstrong,
   "LISA optimal sensitivity", *Phys. Rev. D* **66**, 122002 (2002).
.. [Robson2019] T. Robson, N. J. Cornish and C. Liu, "The construction and use of
   LISA sensitivity curves", *Class. Quantum Grav.* **36**, 105011 (2019).
.. [ShapiroWilk1965] S. S. Shapiro and M. B. Wilk, "An analysis of variance test
   for normality (complete samples)", *Biometrika* **52**, 591–611 (1965).
.. [DAgostinoPearson1973] R. B. D'Agostino and E. S. Pearson, "Tests for departure
   from normality. Empirical results for the distributions of b2 and √b1",
   *Biometrika* **60**, 613–622 (1973).
.. [Kolmogorov1933] A. N. Kolmogorov, "Sulla determinazione empirica di una legge
   di distribuzione", *Giornale dell'Istituto Italiano degli Attuari* **4**,
   83–91 (1933).
.. [Dempster1977] A. P. Dempster, N. M. Laird and D. B. Rubin, "Maximum likelihood
   from incomplete data via the EM algorithm", *J. R. Stat. Soc. B* **39**,
   1–38 (1977).
.. [Schwarz1978] G. Schwarz, "Estimating the dimension of a model",
   *Ann. Statist.* **6**, 461–464 (1978).
.. [Tukey1977] J. W. Tukey, *Exploratory Data Analysis*, Addison-Wesley (1977).
.. [Pedregosa2011] F. Pedregosa et al., "Scikit-learn: Machine learning in
   Python", *J. Mach. Learn. Res.* **12**, 2825–2830 (2011).

LISA Data Challenge datasets and submissions: https://lisa-ldc.lal.in2p3.fr
