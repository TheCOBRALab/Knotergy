@echo on
rem What build.sh does, for Windows. conda-build has already set up Visual Studio's compiler.

if exist build rmdir /s /q build
mkdir build
cd build

rem LIBRARY_PREFIX is the folder Library of the environment: programs go to Library\bin, which is on
rem the PATH, and the parameter files to Library\share\knotergy (FileUtils::resolve_data_path).
cmake .. -G Ninja ^
  -DCMAKE_BUILD_TYPE=Release ^
  -DCMAKE_INSTALL_PREFIX="%LIBRARY_PREFIX%" ^
  -DBUILD_TESTING=OFF
if errorlevel 1 exit 1

cmake --build . --parallel --verbose
if errorlevel 1 exit 1

cmake --install .
if errorlevel 1 exit 1
