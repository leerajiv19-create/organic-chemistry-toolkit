# Data sources and permissions

| Source | Use | Terms |
| --- | --- | --- |
| Daniel Lowe (2017), [Chemical reactions from US patents (1976–Sep2016)](https://doi.org/10.6084/m9.figshare.5104873.v1), grants SMILES archive 8664379 | Reaction centers, bond edits, product prediction and hybrid disconnection ranking: training, validation and chronological evaluation | [CC0 1.0](https://creativecommons.org/publicdomain/zero/1.0/) per [DataCite version record](https://api.datacite.org/dois/10.6084/m9.figshare.5104873.v1). Filtered and deduplicated; bond-change labels derived from Indigo atom maps. Raw data remains outside the project. |
| Locally generated acyclic paths and saturated ring transfer examples | Experimental distance rankers and [Phase 3.5 joint route completion](benchmarks/v1120/completion/README.md) | Produced by running toolkit templates on generated inputs. Completion training uses acyclic stems only. No external training files or pretrained weights for these models. |
| Samuel Genheden, [PaRoutes 2.0 and USPTO-based models](https://doi.org/10.5281/zenodo.7341155), v1 (2022), `ref_routes_n1.json` | Evaluation only | [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). We select subsets, canonicalize structures, extract terminal stock and targets, and compute our own predictions and scores. No endorsement implied. |

PaRoutes reference: Genheden and Bjerrum (2022), [Digital Discovery](https://doi.org/10.1039/D2DD00015F).
The original data stays outside the package. The toolkit's training
scripts use RDKit, scikit-learn and PyTorch, not PaRoutes models. The
hybrid weights combine the Phase 1 atom encoder with a product-bond
classifier trained on the grants archive. PaRoutes IDs and structures
are used for overlap exclusion, not as training examples.
Keep source PDFs, textbook exercises, private course material and benchmark
answers out of model training. Record new sources, versions, changes and
redistribution terms here before using them.
