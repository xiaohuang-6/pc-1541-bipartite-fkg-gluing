# Sources Used for PC-1541

Zero third-party PDFs, `.tex` sources, or official benchmark files are redistributed in this repository. All PDFs listed below were inspected locally outside the repo; SHA-256 hashes of inspected copies are recorded in `data/audit_report.json`.

## Primary Literature

- R. Peled and Y. Spinka, *Three lectures on random proper colorings of $\mathbb{Z}^d$*, `arXiv:2001.11566v2` (24 May 2022), pp. 48–49 (Eq. (66), Fig. 13 "dreidel" graph, visually inspected via rendered PNGs). https://arxiv.org/abs/2001.11566
- J. Kahn and N. Weininger, *Positive association in the fractional fuzzy Potts model*, *Ann. Probab.* **35**(6), 2038–2043 (2007), `arXiv:0711.3136v1`, Crossref DOI `10.1214/009117907000000042`. https://arxiv.org/abs/0711.3136
- S. J. Ferreira and A. D. Sokal, *Antiferromagnetic Potts Models on the Square Lattice: A High-Precision Monte Carlo Study*, *J. Stat. Phys.* **96**, 461–530 (1999), Appendix A, `arXiv:cond-mat/9811345`, Crossref DOI `10.1023/a:1004599121565`. https://arxiv.org/abs/cond-mat/9811345
- C. M. Fortuin, P. W. Kasteleyn, and J. Ginibre, *Correlation inequalities on some partially ordered sets*, *Commun. Math. Phys.* **22**, 89–103 (1971), Crossref DOI `10.1007/bf01651330`.
- O. Häggström, *Positive correlations in the fuzzy Potts model*, *Ann. Appl. Probab.* **9**, 1149–1159 (1999), Crossref-verified DOI `10.1214/aoap/1029962867` (metadata verified via Crossref API; theorem statement with $\alpha q \ge 1, (1 - \alpha)q \ge 1$ taken directly from Kahn–Weininger, `arXiv:0711.3136v1`, p. 2, which we opened locally). Theorem 1 is a direct corollary of this theorem at $\alpha = 1/q$ and is not claimed as new.
- P. C. Fishburn, P. G. Doyle, and L. A. Shepp, *The Match Set of a Random Permutation Has the FKG Property*, *Ann. Probab.* **16**(3), 1194–1214 (1988), Crossref DOI `10.1214/aop/1176991685`.

## Prior Physics Commons Submissions & Problem Page

- OpenRSI Physics Commons problem `PC-001541`: https://openrsi.foundation/openrsi-physics/#commons/p/PC-1541
- F.-Y. Kuang, accepted partial result `#7410` (`1383b090ac3dceabc0aeebfb9c62253e0915d4af`): https://github.com/OpenRSI-Foundation/physics-commons/issues/7410
- Y. Ma, accepted partial result `#12371` (`be40254e7b1ca2388749a0c3b5a4ad4405075c27`): https://github.com/OpenRSI-Foundation/physics-commons/issues/12371

## Audit Note on Dead Citation URL

Bibliography entry `[64]` in `arXiv:2001.11566v2` (p. 54) prints the Oberwolfach report URL `www.mfo.de/document/1701/OWR_2017_01.pdf`; live retrieval returned a 26-byte `NotFound` JSON (`AUD-05` in `data/audit_report.json`). The report text was verified separately only via search index excerpts and is therefore not claimed as a downloaded PDF.
