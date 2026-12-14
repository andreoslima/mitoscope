# Third-party components and licenses

MitoScope's own source is Apache-2.0. Dependencies retain their licenses. No installed wheels, Docker images or system libraries are bundled; the build downloads them. Preserve applicable copyright and license notices when redistributing dependencies or built images.

Inventory based on installed metadata for exact versions pinned in requirements.txt:

| License family | Packages |
| --- | --- |
| Biopython License Agreement (some files dual BSD-3-Clause) | biopython |
| BSD-3-Clause | pandas, numpy, scipy, scikit-learn, uvicorn, starlette, click, joblib, threadpoolctl, contourpy, kiwisolver, idna |
| BSD-2-Clause | xlsxwriter |
| MIT | openpyxl, fastapi, pydantic, anyio, h11, annotated-types, pydantic-core, typing-inspection, pytz, fonttools, pyparsing, six, et-xmlfile, annotated-doc |
| Apache-2.0 | python-multipart, tzdata |
| PSF-2.0 | typing-extensions |
| Matplotlib permissive license (PSF-derived) | matplotlib |
| BSD-style (see upstream text) | cycler |
| Apache-2.0 OR BSD-3-Clause | packaging |
| Dual Apache-2.0 / BSD-style | python-dateutil |
| MIT-CMU / HPND-style | pillow |

See distribution metadata and upstream license files for authoritative terms and bundled components. Biopython: https://github.com/biopython/biopython/blob/master/LICENSE.rst. Python base image: https://hub.docker.com/_/python (PSF and OS component licenses). Nginx: https://hub.docker.com/_/nginx (BSD-2-Clause and OS component licenses). Test tools pytest, httpx, Playwright and Chromium are not bundled.

Source-level compatibility review, not a complete SBOM or legal opinion. Image OS packages, compiled wheels and embedded libraries require separate review before redistribution of prebuilt images.
