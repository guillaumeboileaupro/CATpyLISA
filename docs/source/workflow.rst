Workflow
========

The repository now exposes a single documented entrypoint through ``main.py``.

Quick start
-----------

.. code-block:: bash

   python main.py config show
   python main.py workflow
   python main.py run gb
   python main.py run mbhb
   python main.py run gb-fusion
   python main.py run mbhb-fusion
   python main.py run production-gb-fusion
   python main.py run production-mbhb-fusion
   python main.py doctor

Directory layout
----------------

The active ``workdir`` is expected to contain:

- ``DATA_error_from_posterior``
- ``Figures``
- ``Figures/Vizualisation``
- ``Figures/MBHB``

Legacy compatibility
--------------------

The historic commands remain valid:

.. code-block:: bash

   python -m GalacticBinaries
   python -m MassiveBinariesBlackHoles

Concrete workflow targets
-------------------------

The CLI can execute the legacy scientific scripts directly:

- ``gb-fusion``
- ``gb-visualization``
- ``gb-check-vgb``
- ``mbhb-catalog``
- ``mbhb-fusion``
- ``mbhb-visualization``

Preflight checks
----------------

The CLI can validate expected inputs before running a heavy workflow:

.. code-block:: bash

   python main.py run gb-fusion --preflight-only
   python main.py run mbhb-fusion --preflight-only

Checks are classified as ``required`` or ``optional``.
Only missing ``required`` inputs block execution.

Doctor audit
------------

Use ``doctor`` to audit the active ``workdir`` against multiple workflows:

.. code-block:: bash

   python main.py doctor
   python main.py doctor --target gb-fusion
   python main.py doctor --fix
   python main.py doctor --explain gb-fusion

``doctor --fix`` only creates missing safe directories. It does not create missing data files.
``doctor --explain <target>`` prints the classified prerequisites and the script-level justification.
It also accepts workflow aliases such as ``production-gb-fusion``.

The detailed workflow-to-prerequisite matrix is documented in ``prerequisites.rst``.
