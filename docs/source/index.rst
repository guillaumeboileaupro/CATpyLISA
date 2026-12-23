CATpyLISA
=========

.. raw:: html

   <div class="ui-home">
     <section class="ui-hero">
       <div class="ui-kicker">LISA Catalog Analysis Toolkit</div>
       <h1>Scientific workflows, cleaner entrypoints, clearer navigation.</h1>
       <p>
         CATpyLISA now has a landing page that behaves more like a compact control room:
         start from workflow guidance, jump to prerequisites, then drill into Galactic Binary
         or Massive Black Hole Binary modules without scrolling through a raw index first.
       </p>
       <div class="ui-actions">
         <a class="ui-link" href="workflow.html">Open Workflow Guide</a>
         <a class="ui-link" href="prerequisites.html">Check Prerequisites</a>
         <a class="ui-link" href="#module-zones">Browse Modules</a>
       </div>
     </section>

     <section class="ui-shell">
       <h2>Quick commands</h2>
       <div class="ui-command-list">
         <div class="ui-command">python main.py workflow<span>Overview of the documented operating flow.</span></div>
         <div class="ui-command">python main.py doctor<span>Audit the active workdir before a heavy run.</span></div>
         <div class="ui-command">python main.py run gb-fusion<span>Launch the Galactic Binary fusion entrypoint.</span></div>
         <div class="ui-command">python main.py run mbhb-fusion<span>Launch the MBHB fusion workflow.</span></div>
       </div>
     </section>

     <section class="ui-panel">
       <h2>What this UI surfaces</h2>
       <div class="ui-stat-grid">
         <div class="ui-stat"><strong>2</strong> scientific domains</div>
         <div class="ui-stat"><strong>17+</strong> legacy workflow targets</div>
         <div class="ui-stat"><strong>1</strong> unified CLI entrypoint</div>
         <div class="ui-stat"><strong>0</strong> extra frontend dependencies</div>
       </div>
     </section>

     <section class="ui-panel">
       <h2>Execution path</h2>
       <ol class="ui-timeline">
         <li>Initialize or inspect configuration with <code>python main.py config ...</code>.</li>
         <li>Read the workflow and prerequisite pages before launching long analyses.</li>
         <li>Run <code>doctor</code> or per-target preflight checks to avoid missing-input failures.</li>
         <li>Execute the scientific target you need, while keeping compatibility with legacy scripts.</li>
       </ol>
     </section>

     <section class="ui-shell" id="module-zones">
       <h2>Documentation zones</h2>
       <div class="ui-card-grid">
         <article class="ui-card">
           <h3>Workflow</h3>
           <p>Use the new project-level commands, understand directory conventions, and navigate the modernized control layer.</p>
           <p><a href="workflow.html">Open workflow documentation</a></p>
         </article>
         <article class="ui-card">
           <h3>User UI</h3>
           <p>Use the local control panel to choose a workflow, inspect required inputs, and fill scientific parameters where supported.</p>
           <p><a href="ui_user_guide.html">Open UI guide</a></p>
         </article>
         <article class="ui-card">
           <h3>Prerequisites</h3>
           <p>Review required versus optional inputs before triggering costly scientific runs.</p>
           <p><a href="prerequisites.html">Open prerequisite matrix</a></p>
         </article>
         <article class="ui-card">
           <h3>Galactic Binaries</h3>
           <p>Fusion, posterior analysis, sky maps, convergence tools, residual dashboards, and related evaluation utilities.</p>
           <p><a href="GalacticBinaries/__init__.html">Open Galactic Binaries docs</a></p>
         </article>
         <article class="ui-card">
           <h3>Massive Black Hole Binaries</h3>
           <p>Catalog handling, visualization, fusion, and evaluation routines for MBHB datasets.</p>
           <p><a href="MassiveBinariesBlackHoles/mbhbCatalogFusion.html">Open MBHB docs</a></p>
         </article>
       </div>
     </section>
   </div>

.. toctree::
   :hidden:
   :maxdepth: 2

   workflow
   methods
   ui_user_guide
   prerequisites
   GalacticBinaries/__init__
   GalacticBinaries/Check_VGB
   GalacticBinaries/compute_overlap_statistics
   GalacticBinaries/Sangria_Analysis
   GalacticBinaries/Main_Sangria_Analysis
   GalacticBinaries/gbeval
   GalacticBinaries/Sky_map
   GalacticBinaries/Generate_sky_map
   GalacticBinaries/Fusion
   GalacticBinaries/Fusion_VGB
   GalacticBinaries/GMM
   GalacticBinaries/Map_Sky
   GalacticBinaries/Prior
   GalacticBinaries/Normal_Test
   GalacticBinaries/Visualization
   GalacticBinaries/Convergence
   GalacticBinaries/Posterior
   MassiveBinariesBlackHoles/visualization_mbhb
   MassiveBinariesBlackHoles/Run_fusion_MBHB
   MassiveBinariesBlackHoles/mbhb_catalog_handler
   MassiveBinariesBlackHoles/mbhbCatalogFusion
   MassiveBinariesBlackHoles/mbhbeval

Indices and tables
------------------

* :ref:`genindex`
* :ref:`modindex`
* :ref:`search`
