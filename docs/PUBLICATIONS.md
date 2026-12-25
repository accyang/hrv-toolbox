# Publications that report heart rate variability

Studies from the Laboratory of Precision Psychiatry and its collaborators that
analysed heart rate variability (HRV), with the indices and settings each one
reports. The list was drawn from the laboratory's publication list
(<https://precisionpsychiatry.org/publications/>) on 25 December 2026.

It is a guide to how HRV has been analysed in these studies, not a statement
about software. Where a paper names its software it is quoted below: several
refer to open-source HRV algorithms, some of them naming PhysioNet, and one
used commercial software. None of them used this toolbox, which was released
afterwards.

How each entry was checked:

- **Methods read** — the settings are stated in the paper's methods, which
  were read in full text on PubMed Central.
- **Abstract only** — only the PubMed abstract was read; settings that the
  abstract does not give are left out.
- **Record only** — PubMed has no abstract for the paper; its record and DOI
  were confirmed but the paper was not read.

All DOIs resolve to the titles given (checked with PubMed and scite).

## Conventions shared by these studies

| Setting | Value | Stated in |
|---|---|---|
| Frequency bands | VLF 0.003-0.04 Hz, LF 0.04-0.15 Hz, HF 0.15-0.40 Hz | Cheng 2009; Chen 2013; Ko 2013; Lu 2016; Chang 2021 |
| Resampling of the tachogram | 4 Hz | Lu 2016 |
| Spectrum | Fast Fourier transform with a Hanning or Welch window | Chen 2013; Lu 2016 |
| Long recordings | spectrum of non-overlapping segments, averaged over the recording: 5 minutes (Lu 2016) or 30 minutes (Chen 2013) | Lu 2016; Chen 2013 |
| Spectral power | natural logarithm before statistics | Cheng 2009; Chen 2013; Ko 2013; Lu 2016; Chang 2021 |
| Detrended fluctuation analysis | α1 over 4 to 11 beats, α2 above 11 beats | Ko 2013 |
| Recording quality (24-hour) | more than 18 hours of good-quality signal; recordings with more than 5% rejected intervals excluded | Lu 2016; Chang 2021 |

## Studies

| Paper | Recording and sample | HRV indices and settings | Checked |
|---|---|---|---|
| Yang AC, Tsai SJ, Hong CJ, Yang CH, Hsieh CH, Liu ME. Association between heart rate variability and cognitive function in elderly community-dwelling men without dementia: a preliminary report. *J Am Geriatr Soc*. 2008;56(5):958-960. [doi:10.1111/j.1532-5415.2008.01662.x](https://doi.org/10.1111/j.1532-5415.2008.01662.x). PMID 18454763 | Letter | Not read | Record only |
| Cheng D, Tsai SJ, Hong CJ, Yang AC. Reduced physiological complexity in robust elderly adults with the APOE ε4 allele. *PLoS One*. 2009;4(11):e7733. [doi:10.1371/journal.pone.0007733](https://doi.org/10.1371/journal.pone.0007733). PMID 19890394 | Two-hour daytime Holter ECG at 250 Hz; 102 older adults | Mean heart rate, SDNN, RMSSD, pNN50; VLF, LF, HF, LF/HF, log-transformed; multiscale entropy (m = 2, r = 0.15, scales 1-20). "Open source HRV algorithms"; multiscale entropy with the PhysioNet algorithms | Methods read |
| Yang AC, Chen TJ, Tsai SJ, Hong CJ, Kuo CH, et al. BDNF Val66Met polymorphism alters sympathovagal balance in healthy subjects. *Am J Med Genet B Neuropsychiatr Genet*. 2010;153B(5):1024-1030. [doi:10.1002/ajmg.b.31069](https://doi.org/10.1002/ajmg.b.31069). PMID 20213725 | 211 healthy adults | HF power, LF/HF | Abstract only |
| Yang AC, Tsai SJ, Yang CH, Kuo CH, Chen TJ, Hong CJ. Reduced physiologic complexity is associated with poor sleep in patients with major depression and primary insomnia. *J Affect Disord*. 2011;131(1-3):179-185. [doi:10.1016/j.jad.2010.11.030](https://doi.org/10.1016/j.jad.2010.11.030). PMID 21195485 | 24-hour ambulatory ECG; 52 patients with major depression, 47 with primary insomnia, 88 controls | "Standard HRV analysis" and multiscale entropy | Abstract only |
| Chen SP, Yang AC, Fuh JL, Wang SJ. Autonomic dysfunction in reversible cerebral vasoconstriction syndromes. *J Headache Pain*. 2013;14(1):94. [doi:10.1186/1129-2377-14-94](https://doi.org/10.1186/1129-2377-14-94). PMID 24274860 | 24-hour Holter ECG at 250 Hz; 39 patients and 39 controls | Mean heart rate, SDNN, RMSSD, pNN50; total power, VLF, LF, HF, LF/HF, log-transformed; Fourier transform with a Hanning window, averaged over non-overlapping 30-minute segments. "Custom software according to the open source of HRV algorithms" | Methods read |
| Chung MS, Yang AC, Lin YC, Lin CN, Chang FR, et al. Association of altered cardiac autonomic function with psychopathology and metabolic profiles in schizophrenia. *Psychiatry Res*. 2013;210(3):710-715. [doi:10.1016/j.psychres.2013.07.034](https://doi.org/10.1016/j.psychres.2013.07.034). PMID 23978730 | One-hour ECG; 94 patients with schizophrenia and 51 controls | "Vagal-related and complexity" indices; not named in the abstract | Abstract only |
| Ko FY, Yang AC, Tsai SJ, Zhou Y, Xu LM. Physiologic and laboratory correlates of depression, anxiety, and poor sleep in liver cirrhosis. *BMC Gastroenterol*. 2013;13:18. [doi:10.1186/1471-230X-13-18](https://doi.org/10.1186/1471-230X-13-18). PMID 23339829 | Five-minute resting ECG at 256 Hz; 125 patients and 55 controls | Mean heart rate, SDNN, RMSSD; VLF, LF, HF, LF/HF, log-transformed; detrended fluctuation analysis with α1 over 4-11 beats and α2 above 11 beats. "Open source HRV algorithms" | Methods read |
| Lu DY, Yang AC, Cheng HM, Lu TM, Yu WC, et al. Heart rate variability is associated with exercise capacity in patients with cardiac syndrome X. *PLoS One*. 2016;11(1):e0144935. [doi:10.1371/journal.pone.0144935](https://doi.org/10.1371/journal.pone.0144935). PMID 26812652 | 24-hour Holter ECG with more than 18 hours of good-quality normal intervals; 238 patients | VLF, LF, HF, total power, LF/HF, log-transformed; ectopic beats removed and gaps filled by linear interpolation; tachogram resampled at 4 Hz; Fourier transform with a Welch window on non-overlapping 5-minute windows, averaged. "Open source HRV algorithms", PhysioNet | Methods read |
| Ho CN, Fu PH, Chen JY, Hung KC, Chang JH, et al. Heart rate variability and surgical pleth index under anesthesia in poor and normal sleepers. *J Clin Monit Comput*. 2020;34(6):1311-1319. [doi:10.1007/s10877-019-00450-5](https://doi.org/10.1007/s10877-019-00450-5). PMID 31872311 | ECG at four stages of surgery under general anaesthesia; 61 women | RMSSD, pNN50; VLF, LF, HF | Abstract only |
| Lin CY, Tsai SJ, Peng CK, Yang AC. Sleep state instabilities in patients with periodic limb movements in sleep - detection and quantification with heart rate variability. *Psychiatry Res*. 2020;293:113454. [doi:10.1016/j.psychres.2020.113454](https://doi.org/10.1016/j.psychres.2020.113454). PMID 32977051 | Polysomnography; 15 patients and 53 controls | Parasympathetic- and sympathetic-related indices; not named in the abstract | Abstract only |
| Chang HC, Huang CJ, Yang AC, Cheng HM, Chuang SY, et al. Role of heart rate variability in association between glomerular hyperfiltration and all-cause mortality. *J Am Heart Assoc*. 2021;10(24):e021585. [doi:10.1161/JAHA.121.021585](https://doi.org/10.1161/JAHA.121.021585). PMID 34889105 | 24-hour ambulatory ECG with more than 18 hours of good-quality signal; 1,615 participants | Mean heart rate, SDNN, SDANN, RMSSD, pNN20; VLF, LF, HF, total power, log-transformed; sample entropy. Ectopic and unrecognised beats excluded; recordings with more than 5% rejected intervals excluded. "Open-source HRV algorithms" | Methods read |
| Tsai HJ, Kuo TBJ, Yang AC, Tsai SJ, Yang CCH. Difficulty in initiating sleep is associated with poor morning cardiovascular function. *Psychiatry Res*. 2021;295:113518. [doi:10.1016/j.psychres.2020.113518](https://doi.org/10.1016/j.psychres.2020.113518). PMID 33189366 | Ten minutes of ECG and blood pressure after waking; 15 good sleepers and 13 with insomnia | Total power, HF (with blood pressure variability and baroreflex sensitivity) | Abstract only |
| Tsai HJ, Yang AC, Tsai SJ, Ma Y, Kuo TBJ, et al. Associations of reduced sympathetic neural activity and elevated baroreflex sensitivity with non-rapid eye movement sleep: evidence from electroencephalogram- and electrocardiogram-based sleep staging. *Psychosom Med*. 2022;84(5):621-631. [doi:10.1097/PSY.0000000000001079](https://doi.org/10.1097/PSY.0000000000001079). PMID 35420584 | Polysomnography with beat-to-beat blood pressure; 24 nights from 15 participants | Total power (with blood pressure variability and baroreflex sensitivity) | Abstract only |
| Lee LA, Chuang HH, Hsieh HS, Wang CY, Chuang LP, et al. Using sleep heart rate variability to investigate the sleep quality in children with obstructive sleep apnea. *Front Public Health*. 2023;11:1103085. [doi:10.3389/fpubh.2023.1103085](https://doi.org/10.3389/fpubh.2023.1103085). PMID 36923030 | Overnight polysomnography; 76 children | SDNN, RMSSD, pNN50; total power, VLF, LF, LF%, HF, LF/HF. Commercial sleep software | Methods read |
| Ho CN, Fu PH, Hung KC, Wang LK, Lin YT, et al. Prediction of early postoperative pain using sleep quality and heart rate variability. *Pain Pract*. 2024;24(1):82-90. [doi:10.1111/papr.13288](https://doi.org/10.1111/papr.13288). PMID 37615236 | ECG during surgery; 169 women | RMSSD, pNN50; HF, total power; SD2; α1 | Abstract only |

The laboratory's list also carries a review that is not indexed in PubMed and
was not checked: Yang AC, et al. Heart rate variability in psychiatric
disorders. *Taiwanese Journal of Psychiatry*. 2010;24(2):99-109.

Other analyses of the heartbeat by the laboratory, such as cardiopulmonary
coupling, the information-based similarity index and multiscale entropy, are
separate methods and are not part of this toolbox. Multiscale entropy is in the
[msentropy toolbox](https://github.com/accyang/msentropy).

## Method

- Task Force of the European Society of Cardiology and the North American Society of Pacing and Electrophysiology. Heart rate variability: standards of measurement, physiological interpretation and clinical use. *Circulation*. 1996;93(5):1043-1065. [doi:10.1161/01.CIR.93.5.1043](https://doi.org/10.1161/01.CIR.93.5.1043). PMID 8598068
- Peng CK, Havlin S, Stanley HE, Goldberger AL. Quantification of scaling exponents and crossover phenomena in nonstationary heartbeat time series. *Chaos*. 1995;5(1):82-87. [doi:10.1063/1.166141](https://doi.org/10.1063/1.166141). PMID 11538314
- Brennan M, Palaniswami M, Kamen P. Do existing measures of Poincaré plot geometry reflect nonlinear features of heart rate variability? *IEEE Trans Biomed Eng*. 2001;48(11):1342-1347. [doi:10.1109/10.959330](https://doi.org/10.1109/10.959330). PMID 11686633
- Mietus JE, Peng CK, Henry I, Goldsmith RL, Goldberger AL. The pNNx files: re-examining a widely used heart rate variability measure. *Heart*. 2002;88(4):378-380. [doi:10.1136/heart.88.4.378](https://doi.org/10.1136/heart.88.4.378). PMID 12231596
- Goldberger AL, Amaral LA, Glass L, Hausdorff JM, Ivanov PC, et al. PhysioBank, PhysioToolkit, and PhysioNet: components of a new research resource for complex physiologic signals. *Circulation*. 2000;101(23):e215-e220. [doi:10.1161/01.CIR.101.23.e215](https://doi.org/10.1161/01.CIR.101.23.e215). PMID 10851218
