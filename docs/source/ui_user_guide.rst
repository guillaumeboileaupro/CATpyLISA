User Interface
==============

The repository now includes a local browser interface for running workflows:

.. code-block:: bash

   python main.py ui

Then open:

.. code-block:: text

   http://127.0.0.1:8765

What the interface does
-----------------------

- Lets users edit ``config.yaml`` values such as ``project_root`` and ``workdir``.
- Shows the selected workflow source file, primary class, output area, and required inputs.
- Exposes generic controls such as ``dry-run``, ``preflight-only``, and ``doctor``.
- Exposes scientific parameters for workflows where overrides are supported.

Supported scientific overrides
------------------------------

The interface can currently apply scientific overrides directly for:

- ``gb-fusion``
- ``gb-convergence``
- ``gb-sangria-analysis``
- ``mbhb-fusion``

For the other workflows, the interface already documents the scientific context and required inputs, but the legacy scripts still keep most scientific choices hard-coded.

Recommended user flow
---------------------

1. Start the interface with ``python main.py ui``.
2. Fill ``project_root`` and ``workdir``.
3. Save the configuration.
4. Select a workflow target.
5. Review the required inputs shown in the documentation panel.
6. Run ``doctor`` before a long computation.
7. Adjust scientific parameters whenever the interface marks them as ``applied``.
8. Use ``dry-run`` once to confirm the routing, then run the workflow.
