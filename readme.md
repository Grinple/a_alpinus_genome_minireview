# A review on the genome of Arthrobacter alpinus
Made by Alexandr Gerasimov,
Faculty of Bioengineering and Bioinformatics,
Lomonosov Moscow State university

This project features the computational part of our research on Artrobacter alpinus (further referred to as A.alpinus) which was not calculated via spreadsheets.

Installation
------------
The project is designed as a Python library. However, due to possible compatibility errors it is advised to install this project into a local Python environment.

If you already have Python on your computer, run
`python -m venv .venv`
to install the virtual environment while in the the root folder of the project. If not, download it from official site.

To activate the environment, paste
`source .venv/bin/activate` on Unix-like operating systems or
`.venv/Scripts/Activate.ps1` on Windows.
On Windows you might have to change the execution policy beforehand. To do this, paste
`Set-ExecutionPolicy -Scope Process -ExecutionPolicy RemoteSigned`

Make sure to have downloaded both full `./src` folder and `./pyproject.toml` from the GitHub repository. After that, while in virtual environment, run
`python -m pip install -e .`

Now you're ready to use this project!

Usage
-----
The project is designed to require minimal pasting of commands. However, if something isn't working, manually executing all three files in `./src/loaders` folder should prove helpful. The results of every computation are stored in `./artifacts/task{N}` folders and sometimes displayed in the command line, where `N` corresponds to a number task executed (`A -> 1`, `B -> 2` or `C -> 3`).
To execute a task, write `python.exe .\src\tasks\task{N}\{main_file}.py` in command line. `{main}` is given for each task in the text below.

**Task A:** counting GC-content and presence of DNA dimers/monomers (single nucleotides) in the genome of A.alpinus.
  The description is pretty self-explanatory beside the fact that we also compute the relation between actual presence of DNA dimers and their presence under the assumption of independency of nucleotides occurence.
  To get the results, write `python.exe .\src\tasks\taskA\get_kmers.py`. The results are given right away in the command line.

**Task B:** extending partial CDSs of A.alpinus  
  Some CDSs in this assembly are marked as "partial" (either missing a start codon, or a stop codon, or both). The goal of this task is to check whether those CDSs are actually truncated by the annotation or genuinely incomplete, and to propose corrected coordinates where possible.

  The pipeline runs two independent analyses:

  **3'-partials (BLASTP).** Each 3'-partial CDS is translated from its annotated start codon up to the first stop codon. The resulting protein is used as a BLASTP query against a database of proteins from closely related Arthrobacter genomes (downloaded automatically via NCBI datasets CLI). For each query, the best hit is reported, and the fraction of the extension that is actually supported by the homolog is calculated. If the hit covers the whole extended protein, the extension is considered validated; if it covers only the original part, the stop codon is most likely genuine (a possible pseudogene); if there are no hits at all, the extension remains unsupported.

  The output is saved to `.\artifacts\task2\partials_summary.csv`. Key columns:

  -   `orig_start`, `orig_end` — coordinates of the CDS as annotated
  -   `ext_start`, `ext_end` — coordinates of the extended version (same as orig + extension to first stop)
  -   `ext_delta_nt` — how many nt were added by the extension
  -   `hit_id`, `hit_def` — best BLASTP hit
  -   `evalue`, `bits`, `identity`, `positives` — BLAST metrics
  -   `coverage` — % of the extended protein covered by the alignment
  -   `query_start`, `query_end` — alignment boundaries in the extended protein (1-based)
  -   `ext_supported_nt` — how many nt of the extension are covered by the hit (0..ext_delta_nt)
  -   `suggested_start`, `suggested_end` — proposed CDS coordinates (equal to `ext_*` when validated)
  -   `note` — human-readable summary: "extension validated", "only X/Y nt covered", "no significant hits", etc.

  **5'-partials (BLASTX).** Each 5'-partial CDS is extended _upstream_ by a nucleotide window of 300 nt (in coding orientation) and used as a BLASTX query. BLASTX translates the nucleotide query in all three frames, so the annotated start codon may sit anywhere inside the window rather than at its beginning. If the alignment starts upstream of the annotated start, the 5' boundary is snapped to the nearest in-frame start codon (ATG / GTG / TTG), scanning upwards until the first in-frame stop. The proposed start is the furthest upstream start codon found.

  The output is saved to `.\artifacts\task2\partials5_summary.csv`. Key columns:

  -   `orig_start`, `orig_end` — coordinates of the CDS as annotated
  -   `w_start`, `w_end` — coordinates of the nucleotide window used as the BLASTX query
  -   `hit_id`, `hit_def` — best BLASTX hit
  -   `evalue`, `bits`, `identity`, `positives` — BLAST metrics
  -   `q_start_nt`, `q_end_nt` — alignment boundaries in the nucleotide window (1-based)
  -   `sbjct_start`, `sbjct_end` — alignment boundaries in the subject protein
  -   `aln_5p` — alignment 5' end mapped back to the genome (before snapping)
  -   `suggested_start`, `suggested_end` — proposed CDS coordinates
  -   `note` — "5' extended by N nt; start codon X", "alignment does not reach upstream", "in-frame stop before any start codon", etc.

  **Caveats:** a few CDSs are annotated as spanning the whole replicon (start == 0, end == replicon length). Those are likely wrapping CDSs misparsed by the loader and are skipped with a warning. They are not expected to shift the conclusions. The 3' and 5' outputs are kept in separate CSVs because the two analyses use different BLAST modes (protein vs translated nucleotide) and different coordinate systems.

  To get the results, write `python .\src\tasks\taskB\write_down.py`. (Use `python` instead of `python.exe` on Unix-like systems.)


**Task C:** testing whether Shine-Dalgarno (SD) motifs are statistically enriched before CDSs  
  In many bacteria, translation initiation relies on the Shine-Dalgarno sequence (a purine-rich motif around AGGAGG) that base-pairs with the 3' end of 16S rRNA. In high-GC Gram-positive bacteria, however, SD usage is debated. This task tests the null hypothesis that SD-like motifs upstream of CDSs occur no more often than expected from the genomic trinucleotide composition alone.

  Approach:
  1.  All CDSs are masked in the genome, and trinucleotide counts are computed for the remaining (non-coding) DNA. This gives a background model that already captures the genome's compositional biases (GC content, dinucleotide/trinucleotide biases, etc.).
  2.  A second-order Markov chain (dimer -> base) is fitted to the non-coding trimer counts. The chain is used to generate 10,000 random background sequences per starting dimer, with the same length as the target windows.
  3.  The 3'-terminal 22 nt of the A. alpinus 16S rRNA are extracted (this is the anti-SD region that contacts the mRNA).
  4.  For each CDS (non-partial, on both strands), an upstream window ending at the start codon is extracted. For every window and every background sequence, the minimum free energy (ΔG) of hybridization with the 16S 3' tail is computed using ViennaRNA's `duplexfold`.
  5.  Each window's ΔG is compared to the background distribution that matches its starting dimer. The p-value is the fraction of background sequences with ΔG equal to or lower (stronger binding) than the window's ΔG.

  Output is printed to the command line: mean, median, min and max p-values, plus the number of windows with p < 0.05. Results from the current run: mean p-value = 0.559, median p-value = 0.583, fraction p<0.05 = 104 / 2766 (≈ 3.7%). Also a table is generated in `.\artifacts\task3\cdss_p_values.csv` where column `name` shows the protein's name and `p_value` - its p-value.

  **Interpretation:** if SD motifs were strongly enriched, the p-value distribution would be skewed towards 0 (a large number of highly significant sites). Instead, the distribution is close to uniform, which is consistent with no global SD enrichment. The small tail of significant sites (~3.7%) may correspond to genes that do use SD, but does not support a genome-wide SD-driven initiation mechanism. This is in line with reports of SD-independent (leaderless) translation in several actinobacteria, including Arthrobacter.

  **Caveats:** the ΔG computed by `RNA.duplexfold()` is the energy of the hybrid only; it does not model mRNA secondary structure around the site, nor the spacing between the SD motif and the start codon. It is a useful relative score, not an absolute predictor of translation efficiency. The 16S 3' tail used is the last 22 nt of the annotated 16S rRNA. The anti-SD core (CCUCC) is highly conserved across bacteria, so this tail should contain the relevant binding region. A small number of wrapping CDSs (1) are skipped (see Task B caveats).

  To get the results, write `python .\src\tasks\taskC\run_sd_test.py`.

Acknowledgments
---------------

This project relies on the following external tools and libraries:
- NCBI Datasets CLI – Used for retrieving the protein information of other Arthrobacter species from NCBI.
  - Reference: National Center for Biotechnology Information (NCBI), U.S. National Library of Medicine.
- NCBI BLAST+ – Used for local DNA/protein sequence alignments and homology searches.
  - Citation: Camacho, C., Coulouris, G., Avagyan, V., Ma, N., Papadopoulos, J., Bealer, K., & Madden, T. L. (2009). BLAST+: architecture and applications. BMC Bioinformatics, 10, 421. https://doi.org/10.1186/1471-2105-10-421
- ViennaRNA Package – Used for RNA secondary structure prediction and thermodynamic calculations to determine the ability of 16S rRNA to bind with assumed Shine-Dalgarno regions (installed via PyPI).
  - Citation: Lorenz, R., Bernhart, S. H., Höner zu Siederdissen, C., Tafer, H., Flamm, C., Stadler, P. F., & Hofacker, I. L. (2011). ViennaRNA Package 2.0. Algorithms for Molecular Biology, 6(1), 26. https://doi.org/10.1186/1748-7188-6-26