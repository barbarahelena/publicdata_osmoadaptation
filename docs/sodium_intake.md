# Sodium intake values: rules and sources

This note explains where the sodium intake values used in the ecological analysis come from, which rules were used to choose them, and why some countries keep the IHME estimate. It covers both levels of the analysis: between countries, and between provinces within China.

- Script: [`scripts/03_analysis/osmo_sodium.R`](../scripts/03_analysis/osmo_sodium.R) (`pixi run sodium`)
- Country values: `data/sodium_intake_country.csv`
- Chinese provincial values: `data/sodium_china_provinces.csv`
- Province of each Chinese study: `data/china_study_province.csv`
- Outputs: `results/osmo_covariates/sodium_*.tsv` and `figures/sodium_*.pdf`

All values are **sodium in mg/day**, not salt.

## Why an ecological analysis

Sodium intake is not measured in the metagenome studies. We only know where a participant lives, so every participant in a country (or Chinese province) gets the same value. The unit of analysis is therefore the country or province, not the sample. For each unit the script takes the mean of each osmogene outcome after adjusting for age, BMI, sex, read length and sequencing depth (income group is not adjusted for), and correlates these means with sodium intake (Spearman, exact p-values).

## Country values

### Rule

The rule below was set on 2026-11-30 and applied to every country. Before then, China's IHME value had already been replaced and the UK's IHME value had been flagged as low compared with its national survey, both after results had been seen. To avoid correcting countries one at a time in whichever direction the results suggest, a single rule now decides for all countries, and IHME stays available as a sensitivity analysis.

1. **Use a national estimate of adult 24-h urinary sodium** if one exists. Either a nationally representative survey, or a pooled national estimate (meta-analysis) of 24-h urine studies.
2. **Fieldwork in 2010 or later.** If several estimates qualify, use the most recent.
3. **What counts:** only 24-h urine collections. Spot urine (with any prediction equation), dietary recalls, food records, food frequency questionnaires and household budget surveys do not count, because they underestimate intake or are biased (Kwong et al. 2023). Regional or single-town studies do not count, however well done.
4. **Which number:** the arithmetic mean for adults, converted as mmol × 23 = mg. No correction for sodium lost outside the urine.
5. **Otherwise:** the IHME 2019 modelled estimate from Annex 1 of the WHO global report on sodium intake reduction (2023).

### Values used

| Country | Sodium, mg/day (95% CI) | Source | Method, years, sample | IHME 2019 |
|---|---|---|---|---|
| China | **4175** (3908–4441) | Tan et al. 2019, Fig. 4, whole of China, 2010s: 181.51 mmol/day (169.93–193.09) | Pooled 24-h urine, adults > 16 y | 6954 |
| United Kingdom | **3289** (3160–3418) | Ashford et al. 2020: mean 143 mmol/day | National 24-h urine survey, England, 2018/19, adults 19–64 y, n = 596 | 2780 |
| Israel | **3834** (3697–3971) | Stern et al. 2021: mean 3834 mg/day, SD 1690 | National 24-h urine survey, 2015–17, adults 25–64 y, n = 582 | 3343 |
| United States | **3608** (3414–3803) | Cogswell et al. 2018 | NHANES 24-h urine, 2014, adults 20–69 y, n = 827 | 3492 |
| India | 3873 (3831–3917) | IHME | | 3873 |
| Canada | 3575 (3424–3734) | IHME | | 3575 |
| Germany | 3410 (3242–3579) | IHME | | 3410 |
| Austria | 3386 (3221–3556) | IHME | | 3386 |
| Luxembourg | 3347 (3171–3528) | IHME | | 3347 |
| Iceland | 3317 (3152–3474) | IHME | | 3317 |
| Denmark | 3242 (3089–3409) | IHME | | 3242 |
| Netherlands | 3239 (3090–3399) | IHME | | 3239 |
| Sweden | 3230 (3122–3348) | IHME | | 3230 |
| France | 2976 (2838–3120) | IHME | | 2976 |
| Ireland | 2887 (2742–3034) | IHME | | 2887 |
| Madagascar | 2817 (2669–2975) | IHME | | 2817 |
| Cameroon | 2705 (2543–2887) | IHME | | 2705 |

Notes on the intervals:

- **UK:** the report gives a 95% CI only for salt, 8.40 (8.07–8.73) g/day. The interval here is that CI scaled to the sodium mean.
- **Israel:** the paper gives mean and SD only. The interval is mean ± 1.96 · SD / √n.
- **IHME:** 95% uncertainty intervals as printed in the WHO annex.

The UK value comes from England only. Scotland's 2014 24-h urine survey gave a similar mean to England's survey of the same year (geometric mean 7.1 vs 7.2 g salt/day), so England is taken as representative of the UK.

### Countries that keep the IHME value, and why

| Country | Best national estimate found | Why it does not qualify |
|---|---|---|
| Netherlands | RIVM 2015, 24-h urine, n = 289 (Hendriksen et al. 2016) | One town only (Doetinchem) |
| Ireland | SLÁN 2007, 24-h urine (Perry et al. 2010) | Fieldwork before 2010 |
| Germany | DEGS1 2008–11 (Johner et al. 2015) | Spot urine |
| Austria | National survey (Rippin et al. 2017) | Spot urine |
| Canada | Canadian Health Measures Survey | Spot urine |
| India | National NCD Monitoring Survey 2017–18 | Spot urine; the 24-h urine studies (e.g. Johnson et al. 2017) are regional |
| Denmark | Danish dietary survey 2011–13 | Dietary, mixed methods |
| Sweden | Riksmaten 2010–11 | Dietary records |
| France | INCA 3 | Dietary survey |
| Iceland | Icelandic dietary survey 2010–11 | Dietary survey |
| Luxembourg | ORISCAV-LUX 2 (Vahid et al. 2021) | Food frequency questionnaire |
| Madagascar | none found | — |
| Cameroon | only a regional study from the 1990s | Not national, before 2010 |

The method behind each European country's national estimate is taken from Kwong et al. 2023 (Figure 5 and its reference list). For Canada, India, Madagascar and Cameroon the search was brief (web and PubMed), so these are the entries most worth re-checking.

### Sensitivity analyses (country level)

The script reports every correlation for several subsets (`sodium_spearman.tsv`, heatmap):

- **All countries**: the values above (main analysis).
- **IHME for all countries**: IHME 2019 for every country, China included. Shows how much the choice of source matters.
- **China location-matched**: China gets the mean provincial sodium of its profiled samples (see below) instead of the national value, because the Chinese studies come from a few provinces.
- **Countries with n ≥ 5** samples, and **high-income countries only**.

## Chinese provincial values

### Rule

Provincial values are 24-h urinary sodium from the 2010s, so they follow the same idea as the country rule. The source is the regional breakdown of Tan et al. 2019, as summarised by Action on Salt (2019). Zhejiang is not in that table, so its value comes from a provincial 24-h urine survey (Du et al. 2019, weighted mean 165.52 mmol/day, n = 1500, 2017).

Tan's regional table is published as salt (g/day), with salt = urinary sodium × 2.5. The file keeps the salt value (`salt_g_d`) and converts it back to sodium as g salt × 400 = mg sodium, which undoes Tan's own conversion. Zhejiang is converted directly, 165.52 mmol × 23 = 3807 mg.

| Province | Sodium, mg/day | Salt, g/day | Source |
|---|---|---|---|
| Hong Kong | 3040 | 7.6 | Tan et al. 2019 |
| Guangdong | 3400 | 8.5 | Tan et al. 2019 |
| Jiangxi | 3560 | 8.9 | Tan et al. 2019 |
| Zhejiang | 3807 | 9.5 | Du et al. 2019 |
| Tianjin | 3880 | 9.7 | Tan et al. 2019 |
| Shaanxi | 4040 | 10.1 | Tan et al. 2019 |
| Beijing | 4120 | 10.3 | Tan et al. 2019 |
| Jiangsu | 4240 | 10.6 | Tan et al. 2019 |
| Shanghai, Heilongjiang, Hunan, Gansu | 4360 | 10.9 | Tan et al. 2019 |
| Liaoning, Chongqing, Shanxi | 4600 | 11.5 | Tan et al. 2019 |
| Shandong | 4640 | 11.6 | Tan et al. 2019 |
| Sichuan | 4960 | 12.4 | Tan et al. 2019 |
| Hebei | 5080 | 12.7 | Tan et al. 2019 |
| Ningxia | 5760 | 14.4 | Tan et al. 2019 |

Provinces without a 24-h urine value (Anhui, Fujian, Guizhou, and later Henan, Hubei, Inner Mongolia and Qinghai) are left out of the province analysis. They are not imputed.

### Province of each Chinese study

| Study | Province | Evidence |
|---|---|---|
| JieZ_2017 | Guangdong | Recruited at Guangdong General Hospital, Guangzhou |
| QinJ_2012 | Guangdong (likely) | Clinical co-authors at hospitals in Shenzhen and Guangzhou; the site is not stated in the text |
| QinN_2014 | Zhejiang | First Affiliated Hospital, Zhejiang University, Hangzhou |
| YuJ_2015 | Hong Kong | Chinese University of Hong Kong, Prince of Wales Hospital |
| ZhuF_2020 | Shaanxi | First Affiliated Hospital of Xi'an Jiaotong University; cMD locations Xi'an, Lintong, Hanzhong |
| YeZ_2018 | per participant | Recruited in Chongqing; cMD `location` gives each participant's province |

In five of the six studies the province is the same for every participant, so within China province and study cannot be separated. Read length differs between studies too.

### Sensitivity analyses (province level)

- **Chinese provinces**: all provinces with a value.
- **Chinese provinces, n ≥ 5**: only provinces with at least five samples. Several provinces are represented by a single YeZ_2018 participant, and this subset removes them.

## Known limitations

- **Mixed sources.** Four countries use measured 24-h urine and thirteen use IHME model estimates. The two are not the same quantity. The "IHME for all countries" subset shows the result with a single source.
- **Urine underestimates intake.** About 93% of dietary sodium is excreted in urine (Lucko et al., cited in Kwong et al. 2023). No correction is applied, so urine-based values are slightly low compared with true intake.
- **Different years.** The urine surveys cover 2014–2019 (China: the 2010s); IHME is for 2019. The metagenome samples were collected in different years again.
- **Hong Kong.** YuJ_2015 participants are counted under China, for income group (upper-middle) and for the country value. Hong Kong is high income and has lower sodium than mainland China. Only the province analysis uses a Hong Kong-specific value.
- **Within-country variation** is ignored outside China. For the UK no regional 24-h urine values exist (the national surveys do not report by region; Ji et al. 2013 show a north-south gradient for 2000–01, as maps only), and most UK samples have no location.

## Conversions

| From | To | Factor |
|---|---|---|
| mmol sodium | mg sodium | × 23 |
| g salt (NaCl) | mg sodium | × 393 (exact: 1000 × 22.99 / 58.44); Tan's regional table uses × 400 |
| mg sodium | g salt | × 2.54 / 1000 |
| mmol sodium | g salt | ÷ 17.1 (UK report) |

## References

### Country values used

- Tan M, He FJ, Wang C, MacGregor GA. Twenty-four-hour urinary sodium and potassium excretion in China: a systematic review and meta-analysis. *J Am Heart Assoc* 2019;8:e012923. [doi:10.1161/JAHA.119.012923](https://doi.org/10.1161/JAHA.119.012923)
- Ashford R, Jones K, Collins D, et al. National Diet and Nutrition Survey: assessment of salt intake from urinary sodium in adults (aged 19 to 64 years) in England, 2018 to 2019. London: Public Health England; 2020. [report](https://assets.publishing.service.gov.uk/media/5e7cd9cdd3bf7f133ed1b6a1/Report_England_Sodium_Survey_2018-to-2019__3_.pdf)
- Stern N, Buch A, Goldsmith R, et al. The role of caloric intake in the association of high salt intake with high blood pressure. *Sci Rep* 2021;11:15803. [doi:10.1038/s41598-021-95216-y](https://doi.org/10.1038/s41598-021-95216-y)
- Cogswell ME, Loria CM, Terry AL, et al. Estimated 24-hour urinary sodium and potassium excretion in US adults. *JAMA* 2018;319:1209–1220. [doi:10.1001/jama.2018.1156](https://doi.org/10.1001/jama.2018.1156)
- World Health Organization. WHO global report on sodium intake reduction. Geneva: WHO; 2023. Annex 1 (IHME estimates for 2019). [who.int](https://www.who.int/publications/i/item/9789240069985)

### Provincial values used

- Tan et al. 2019 (above), regional 2010s values as summarised by Action on Salt (2019).
- Du X, Fang L, Xu J, et al. Prevalence, awareness, treatment and control of hypertension and sodium intake in Zhejiang Province, China: a cross-sectional survey in 2017. *PLoS One* 2019. [doi:10.1371/journal.pone.0226756](https://doi.org/10.1371/journal.pone.0226756)

### Used to decide which countries qualify

- Kwong EJL, Whiting S, Bunge AC, et al. Population-level salt intake in the WHO European Region in 2022: a systematic review. *Public Health Nutr* 2023. Source of the method per European country (its Figure 5). [doi:10.1017/S136898002200218X](https://doi.org/10.1017/S136898002200218X)
- Hendriksen M, Etemad Z, van den Bogaard C, et al. Zout-, jodium- en kaliuminname 2015: voedingsstatusonderzoek bij volwassenen uit Doetinchem. Bilthoven: RIVM; 2016.
- Perry IJ, Browne G, Loughrey M, et al. Dietary salt intake and related risk factors in the Irish population. Cork: Safefood; 2010.
- Rippin H, Hutchinson J, Jewell J, et al. Adult nutrient intakes from current national dietary surveys of European populations. *Nutrients* 2017;9:1288. [doi:10.3390/nu9121288](https://doi.org/10.3390/nu9121288)
- Estimating usual sodium intake and sodium-to-potassium molar ratios from urine excretion among Canadian adults: an analysis of the Canadian Health Measures Survey. [PMC8180741](https://pmc.ncbi.nlm.nih.gov/articles/PMC8180741)
- Awareness, behavior, and determinants of dietary salt intake in adults: results from the National NCD Monitoring Survey, India. 2023. [PMC10517942](https://pmc.ncbi.nlm.nih.gov/articles/PMC10517942/)
- Johner SA, Thamm M, Schmitz R, et al. Current daily salt intake in Germany: biomarker-based analysis of the representative DEGS study. *Eur J Nutr* 2015;54:1109–1115. [doi:10.1007/s00394-014-0787-8](https://doi.org/10.1007/s00394-014-0787-8)
- Amcoff E, Edberg A, Enghardt Barbieri H, et al. Riksmaten – vuxna 2010–2011. Uppsala: Livsmedelsverket; 2012.
- Vahid F, Brito A, Le Coroller G, et al. Dietary intake of adult residents in Luxembourg taking part in two cross-sectional studies: ORISCAV-LUX (2007–2008) and ORISCAV-LUX 2 (2016–2017). *Nutrients* 2021;13:4382. [doi:10.3390/nu13124382](https://doi.org/10.3390/nu13124382)
- Anses. Étude individuelle nationale des consommations alimentaires 3 (INCA 3). Maisons-Alfort: Anses; 2017.
- Þorgeirsdóttir H, Valgeirsdóttir H, Gunnarsdóttir I, et al. Hvað borða Íslendingar? Könnun á mataræði Íslendinga 2010–2011. Reykjavík: Embætti landlæknis; 2011.
- DTU Fødevareinstituttet. Danskernes kostvaner 2011–2013: hovedresultater. Søborg: DTU; 2015.
- Johnson C, Mohan S, Rogers K, et al. Mean dietary salt intake in urban and rural areas in India: a population survey of 1395 persons. *J Am Heart Assoc* 2017. [doi:10.1161/JAHA.116.004547](https://doi.org/10.1161/JAHA.116.004547)
- Salt intakes in sub-Saharan Africa: a systematic review and meta-regression. [PMC4709973](https://pmc.ncbi.nlm.nih.gov/articles/PMC4709973/)

### Background

- Food Standards Scotland. A survey of 24 hour urinary sodium excretion in a representative sample of the Scottish population (2014). [foodstandards.gov.scot](https://www.foodstandards.gov.scot/publications-and-research/publications/a-survey-of-24-hour-urinary-sodium-excretion-in-a-representative-sample-of-)
- Ji C, Kandala NB, Cappuccio FP. Spatial variation of salt intake in Britain and association with socioeconomic status. *BMJ Open* 2013;3:e002246. [doi:10.1136/bmjopen-2012-002246](https://doi.org/10.1136/bmjopen-2012-002246)

### Chinese study locations

- JieZ_2017: [doi:10.1038/s41467-017-00900-1](https://doi.org/10.1038/s41467-017-00900-1)
- QinJ_2012: [doi:10.1038/nature11450](https://doi.org/10.1038/nature11450)
- QinN_2014: [doi:10.1038/nature13568](https://doi.org/10.1038/nature13568)
- YuJ_2015: [doi:10.1136/gutjnl-2015-309800](https://doi.org/10.1136/gutjnl-2015-309800)
- ZhuF_2020: [doi:10.1038/s41467-020-15457-9](https://doi.org/10.1038/s41467-020-15457-9)
- YeZ_2018: [doi:10.1186/s40168-018-0520-6](https://doi.org/10.1186/s40168-018-0520-6)
