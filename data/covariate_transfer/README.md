# AlphaEarth reference surface

The bundled `data/reference/alphaearth_reference_100cm.tif` contains a 0–100 cm stock estimate built from published Janousek cores and 2024 AlphaEarth embeddings. Run Parts 1 and 2.1 to create the workshop grid, then run [Part2.3_Bayesian_Update.R](../../Part2.3_Bayesian_Update.R) to test whether the reference improves whole-plot predictions. The stock and uncertainty comparisons are in `outputs/script2_bayesian/100cm/`.

## Rebuild the reference

Run [Part2.3_AlphaEarth_Transfer.R](../../Part2.3_AlphaEarth_Transfer.R) for another supported depth or grid. It selects donor cores measured to the reporting depth and weights their published stocks by cosine similarity across the embeddings. It writes the raw surface, effective donor counts and maximum similarity to `outputs/script3_alphaearth/<depth>cm/`. No local stock measurements enter those estimates. For a site with known habitat, set the corresponding donor habitat in the script.

Keep the Janousek embedding CSV and all six 2024 study-area tiles in this folder. A single same-year GeoTIFF also works. The builder samples the mosaic at the local cores and grid points. The effective donor count shows how many donors contribute materially to a prediction. Maximum similarity describes the single closest embedding match.

## Export for another site

Open [Part2.2_Covaraince_Helper.js](../../Part2.2_Covaraince_Helper.js) in Earth Engine. Set `exportAlphaEarth` to `true`, set the study area and core asset IDs, and use the same embedding year in the helper and R script. Download the Janousek CSV and study-area GeoTIFF exports into this folder and keep their export names. The `upload/` folder holds the example inputs. [Earth Engine image export guide](https://developers.google.com/earth-engine/guides/exporting_images)

The AlphaEarth Foundations Satellite Embedding dataset is produced by Google and Google DeepMind. [Satellite Embedding V1 catalog](https://developers.google.com/earth-engine/datasets/catalog/GOOGLE_SATELLITE_EMBEDDING_V1_ANNUAL) · [Janousek et al. reference data](https://doi.org/10.25573/SERC.28127486)
