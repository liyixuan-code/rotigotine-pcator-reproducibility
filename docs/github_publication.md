# Publishing this repository on GitHub

## Recommended route

1. Install Git and Git LFS.
2. Create an empty public GitHub repository, for example `rotigotine-pcator-reproducibility`.
3. Copy the contents of this directory into a local folder.
4. Confirm the author list, DOI placeholders, and license.
5. Run:

```bash
git init
git lfs install
git add .gitattributes .gitignore
git add .
git commit -m "Release reproducibility package v1.0.0"
git branch -M main
git remote add origin https://github.com/YOUR-ACCOUNT/rotigotine-pcator-reproducibility.git
git push -u origin main
```

Alternatively, with GitHub CLI:

```bash
gh repo create rotigotine-pcator-reproducibility --public --source=. --remote=origin --push
```

## Release and DOI

Create a GitHub release tagged `v1.0.0`. Then connect the public repository to Zenodo and enable archiving. Zenodo will archive the GitHub release and issue a DOI. Add that DOI to `CITATION.cff`, `README.md`, the manuscript Data availability statement, and the Supplementary Information.

## Large files

The repository includes Gaussian logs, archives, SDF, DOCX, and PDF files. `.gitattributes` is supplied so these file types are tracked with Git LFS. Do not commit the complete release ZIP as an ordinary Git object. Use Git LFS, a GitHub Release asset, or Zenodo for the final release ZIP.
