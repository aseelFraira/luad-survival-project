# Single-Cell RNA-Seq: Study & Defense Guide
This guide translates the dense bioinformatics code from your single-cell analysis into simple, defensive concepts so you can easily present and explain your choices.

## CORE CONCEPT: The Giant Spreadsheet
At its core, your completely raw single-cell data is just a massive Excel spreadsheet. 
* **Rows:** Genes (e.g., KRT19 for tumor, CD3E for immune)
* **Columns:** Individual Cells
* **Numbers:** How many copies of that gene were found in that specific cell.

---

## SCRIPT 1: Pre-Processing & QC (`02_sc_preprocessing.R`)
Before we can run statistics, we must clean the data. The 10X Genomics machine attempts to trap a single cell inside a microscopic water droplet to count its genes, but it makes mistakes. This is why we filter!

### Defense 1: Why filter cells with < 200 genes? (The Empty Balloon)
* **The Concept:** Sometimes the machine traps a droplet, but there is no cell inside—it only captures floating biological dust (ambient RNA). 
* **The Defense:** "200 detected genes is the biological minimum for a viable cell. Anything with fewer than 200 genes lacks transcriptomic complexity and is likely just an empty droplet capturing background noise."

### Defense 2: Why filter cells with > 10,000 genes? (The Double Balloon)
* **The Concept:** Sometimes the machine accidentally traps TWO cells (e.g., a tumor cell and a T-cell) in the exact same droplet. The spreadsheet will show impossibly high, conflicting genes.
* **The Defense:** "If we don't cap the maximum genes, we will include 'doublets'—two cells merged together. These will form artificial hybrid clusters on our UMAP and look like fake, newly discovered cell types."

### Defense 3: Why use a 20% Mitochondrial cutoff? (The Exploded Cell)
* **The Concept:** When a cell is sick or bursts, its normal RNA leaks out, but the tough mitochondria stay trapped. A cell with an overwhelmingly high % of mitochondrial genes is just a dying cell.
* **The Defense:** "A strict 5% cutoff is for healthy blood cells. Lung tumors are highly metabolic, stressed tissues that naturally have higher mitochondrial fractions. A 20% cutoff is necessary to remove truly dying cells while preserving the physically real, active tumor cells."

### Defense 4: Why skip Normalization (`SCTransform`)?
* **The Defense:** "The published dataset provided by Kim et al. was already log2(TPM+1) normalized. Attempting to run standard normalization tools on data that is already in log2 space severely skews the variance and mathematically corrupts the biological differences. You never double-normalize."

### Concept: PCA & UMAP (Drawing the Map)
* **The Concept:** Humans can't visualize a spreadsheet with 2,000 genes. UMAP squishes that data down into a 2D map. Cells with similar gene expressions are forced to clump together into "islands" or clusters (e.g., all T-cells clump together, all tumor cells clump together).

---

## SCRIPT 2: The tS2 Signature Analysis (`03_sc_ts2_analysis.R`)
Now that the map is drawn, we must prove our core scientific hypothesis!

### Concept 1: The Wanted Poster (`AddModuleScore`)
* **The Concept:** You tell the computer to search for the "tS2" signature (IGFBP3, S100A2, KRT19). The algorithm grades every single cell and gives it a test score based on how strongly it matches those 3 genes. A high score means the cell perfectly matches the tS2 state.

### Concept 2: Coloring the Map (`FeaturePlot`)
* **The Concept:** The computer literally colors in your UMAP islands based on those test scores. Low scores are grey, high scores are bright red. This visually highlights exactly *which* island of cells the tS2 signature is coming from.

### Concept 3: The Showdown & Statistical Proof (`VlnPlot` & `wilcox.test`)
* **The Concept:** We isolate the Epithelial cells (where lung cancer starts) and split them into two groups: Normal Lung vs Tumor Lung. We put their test scores on a boxplot/violin plot and run a statistical test.
* **The Biological Conclusion:** This mathematically proves your hypothesis. "The tS2 signature is significantly higher in the malignant tumor cells than in the healthy lung cells, confirming that tS2 is a signature driven by the cancer itself."

---

## BROAD DEFENSE: Why Bulk vs. Single-Cell?
* **The Question:** Why is patient survival done using Bulk RNA data, but we still needed Single-Cell data?
* **The Defense:** "Bulk RNA data acts as our population-level clinical telescope, tracking 5-year patient survival across hundreds of people. However, bulk data is a 'smoothie' of all cell types mixed together. We used Single-Cell analysis as our microscope to zoom in and prove that the dangerous tS2 signal originates specifically from the epithelial tumor cells, not immune cells."
