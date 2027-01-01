(Works on Linux, macOS and Windows)

## Install build tools

- Download conda and run `conda install anaconda-client conda-build` to install the build tools and upload tools

## How to build the package

- Start in the Knotergy folder
- Run `Conda activate` if conda isn't currently active
- Run `conda config --add channels conda-forge`
- Run `conda build ./conda_recipe` to build package
- Run `conda install --use-local knotergy` to install (case sensitive)
- Run `Knotergy --help` to insure it installed properly (case sensitive)

### Windows

- Install Visual Studio 2022 or its Build Tools, with "Desktop development with C++". conda-build looks for this
  version (`conda_build_config.yaml`). A newer Visual Studio needs the component "MSVC v143" in addition
- Use the Anaconda Prompt, and run `set PYTHONUTF8=1` first: some parameter folders have a Ψ in their names
- The package is built by `bld.bat` instead of `build.sh`

If you want to uninstall the package, run `conda remove Knotergy` & `conda build purge`

## Automated Package Upload

### How to upload

- Update the version number in meta.yaml
- To try it first: on GitHub, go to Actions -> Conda Build & Upload -> Run workflow, and uncheck "Upload". This builds
  and tests the packages of every platform and uploads nothing
- Draft a new release on github

### Update key (Expires on: 2027/06/09)

- Have an account at https://anaconda.org/ with access to COBRALab
- Got to https://anaconda.org/COBRALab/settings/access
- Check the boxes next to `Allow write access to the API site` & `Allow access to all package repositories`
- Press `Create` and scroll down until you see the name of the key you just created, then press `view`
- Copy the token, and open github, then go to the repository you're trying to update
- Go to settings -> Secrets and variables -> Actions -> Secrets
- Under "Repository secrets" press edit (the little pencil) next to `ANACONDA_API_TOKEN`. Then paste the new token
- Press `Update secret` and you're done!

## Manual Package Upload

### Setup Conda Account (For uploading packages)

- Create an account at https://anaconda.org/
- Type `anaconda login` in terminal and login to your account
- Run `conda config --set anaconda_upload no` to prevent automatic uploads to anaconda after every build

### Upload package

- Find the package you built using `conda build ./conda_recipe --output`
- Type `anaconda upload -u COBRALab /path/to/package.conda`
- You must be added to the organization for this to work
- Please update the version in the meta.yaml file before uploading
