import os
import shlex
import sys
from distutils.file_util import copy_file
from pathlib import Path
from shutil import copytree, rmtree, ignore_patterns
from subprocess import call, check_call
import sysconfig
from textwrap import dedent

from setuptools import Extension, find_packages, setup
from setuptools.command.build_ext import build_ext as build_ext_orig

# RDKit version to build (tag from github repository)
rdkit_tag = "Release_2026_09_3"

# RDKIT_NANOBIND_ABI3=1 builds the nanobind wrappers instead of boost.python (for Python >= 3.12)
NANOBIND_ABI3 = os.environ.get("RDKIT_NANOBIND_ABI3") == "1"

version = rdkit_tag.replace("Release_", "").replace("_", ".")
if NANOBIND_ABI3:
    # abi3 wheels are always published as pre-release
    # Install with pip install rdkit==2026.9.3a1
    version += os.environ.get("RDKIT_ABI3_PRERELEASE", "a1")
     

with open("README.md", "r", encoding="utf-8") as fh:
    long_description = fh.read()


class RDKit(Extension):
    def __init__(self, name, **kwargs):
        super().__init__(name, sources=[])
        self.__dict__.update(kwargs)


class BuildRDKit(build_ext_orig):
    def run(self):
        for ext in self.extensions:
            self.build_rdkit(ext)
        super().run()

    def get_ext_filename(self, ext_name):
        ext_path = ext_name.split(".")
        return os.path.join(*ext_path)

    def conan_install(self, boost_version, conan_toolchain_path):
        """Run the Conan"""

        # Create default profile if it doesn't exist (Conan 2 requirement)
        check_call(["conan", "profile", "detect", "--exist-ok"])

        # This modified conanfile.py for boost does not link libpython*.so
        # When building a platform wheel, we don't want to link libpython*.so.
        mod_conan_path = "conan_boost_mod"

        # Export the modified boost version
        check_call(
            [
                "conan",
                "export",
                f"{mod_conan_path}/all/",
                f"--name=boost",
                f"--version={boost_version}",
                f"--user=chris",
                f"--channel=mod_boost",
            ]
        )

        # run conan install using conanfile.py
        cmd = [
            "conan",
            "install",
            ".",  # Use current directory with conanfile.py
            # build all missing
            "--build=missing",
            "--output-folder",
            f"{conan_toolchain_path}",
            # copies files to output folder
            "--deployer=direct_deploy",
        ]

        if sys.platform == "win32":
            cmd += ["--profile:build", "default"]

        # but force build b2 on linux
        if "linux" in sys.platform:
            cmd += ["--build=b2/*", "--profile:build", "default"]
            # Conan Center binaries are built against glibc and the package ID
            # does not record the libc, so on musl build everything from source
            import platform
            if platform.libc_ver()[0] != "glibc":
                cmd += ["--build=*"]

        check_call(cmd)

    def build_rdkit(self, ext):
        """Build RDKit

        Steps:
        (1) Use Conan to install boost and other libraries
        (2) Build RDKit
        (3) Copy RDKit and additional files to the wheel path
        (4) Copy the libraries to system paths
        """

        cwd = Path().absolute()

        # Install boost and other libraries using Conan
        conan_toolchain_path = cwd / "conan"
        conan_toolchain_path.mkdir(parents=True, exist_ok=True)
        boost_version = "1.85.0"

        boost_lib_version = "_".join(boost_version.split(".")[:2])
        self.conan_install(boost_version, conan_toolchain_path)

        # Build RDkit
        # Define paths
        build_path = Path(self.build_temp).absolute()
        build_path.mkdir(parents=True, exist_ok=True)
        os.chdir(str(build_path))

        rdkit_install_path = build_path / "rdkit_install"
        rdkit_install_path.mkdir(parents=True, exist_ok=True)

        # Clone RDKit from git at rdkit_tag
        check_call(
            [
                "git",
                "clone",
                "--depth",
                "1",
                "-b",
                f"{ext.rdkit_tag}",
                "https://github.com/rdkit/rdkit",
            ]
        )

        # Location of license file
        license_file = build_path / "rdkit" / "license.txt"

        # Start build process
        os.chdir(str("rdkit"))
    
        import fileinput

        def replace_all(file, search_exp, replace_exp):
            with fileinput.input(file, inplace=True) as f:
                for line in f:
                    if search_exp in line:
                        line = line.replace(search_exp, replace_exp)
                    print(line, end="")

        # in Release_2026_09_1: requires Development.Embed component
        # manylinux Python installs don't provide libpython, so find_package(Python ...) fails
        # Make it optional
        replace_all(
            "CMakeLists.txt",
            "find_package(Python COMPONENTS Interpreter Development.Module Development.Embed NumPy)",
            "find_package(Python COMPONENTS Interpreter Development.Module NumPy OPTIONAL_COMPONENTS Development.Embed)",
        )

        # Release_2026_09_1 added RDKit::detail::RecursiveLocker in SubstructMatch.cpp, but the struct carries no export macro.
        # Wrap/Mol.cpp uses it, so rdchem fails to link on Windows
        replace_all(
            "Code/GraphMol/Substruct/SubstructDetails.h",
            "struct RecursiveLocker {",
            "struct RDKIT_SUBSTRUCTMATCH_EXPORT RecursiveLocker {",
        )

        if NANOBIND_ABI3:
            def patch(file, old, new):
                text = Path(file).read_text()
                if old not in text:
                    raise RuntimeError(f"nanobind abi3 patch no longer applies to {file}: {old!r}")
                Path(file).write_text(text.replace(old, new))

            # nanobind silently falls back to a version-specific build unless
            # Python::SABIModule exists, so request it explicitly.
            patch(
                "CMakeLists.txt",
                "find_package(Python 3.9 COMPONENTS Interpreter ${DEV_MODULE} NumPy REQUIRED)",
                "find_package(Python 3.12 COMPONENTS Interpreter ${DEV_MODULE} Development.SABIModule NumPy REQUIRED)",
            )
            # Build every extension against the stable ABI. With STABLE_ABI the
            # shared nanobind library target is called nanobind-abi3.
            utils = "Code/cmake/Modules/RDKitUtils.cmake"
            patch(utils, "nanobind_add_module(${RDKPY_NAME} NB_SHARED ${RDKPY_SOURCES})",
                  "nanobind_add_module(${RDKPY_NAME} NB_SHARED STABLE_ABI ${RDKPY_SOURCES})")
            patch(utils, "set_target_properties(nanobind\n", "set_target_properties(nanobind-abi3\n")
            patch(utils, "INSTALL(TARGETS nanobind ", "INSTALL(TARGETS nanobind-abi3 ")

            # Missing comma: the docstring is concatenated onto the argument
            # name, so the keyword becomes "whatSets a marker ..." at runtime.
            patch(
                "Code/GraphMol/nbWrap/Atom.cpp",
                '"what"_a\n             "Sets a marker on the atom that *disallows* implicit Hs.\\n"',
                '"what"_a,\n             "Sets a marker on the atom that *disallows* implicit Hs.\\n"',
            )

            # rdFMCS reads Py_TYPE(obj)->tp_dict, but PyTypeObject is opaque
            # under the limited API. Look the name up in type(obj).__dict__
            # with stable-ABI calls instead (same borrowed-pointer semantics).
            import re
            fmcs = "Code/GraphMol/FMCS/nbWrap/rdFMCS.cpp"
            text = Path(fmcs).read_text()
            text, n = re.subn(
                r"PyDict_GetItemString\(\s*Py_TYPE\((\w+)\.ptr\(\)\)->tp_dict,\s*(\w+)\)",
                r"rdkit_abi3_type_dict_item(\1.ptr(), \2)",
                text,
            )
            if n != 5:
                raise RuntimeError(f"nanobind abi3 patch: expected 5 tp_dict uses in {fmcs}, found {n}")
            
            Path(fmcs).write_text(text)
            patch(
                fmcs,
                "using namespace nb::literals;\n",
                dedent("""\
                    using namespace nb::literals;

                    // Limited-API replacement for PyDict_GetItemString(Py_TYPE(obj)->tp_dict, name)
                    static PyObject *rdkit_abi3_type_dict_item(PyObject *obj, const char *name) {
                      PyObject *dict = PyObject_GetAttrString((PyObject *)Py_TYPE(obj), "__dict__");
                      if (!dict) { PyErr_Clear(); return nullptr; }
                      PyObject *item = PyMapping_GetItemString(dict, name);
                      Py_DECREF(dict);
                      if (!item) { PyErr_Clear(); return nullptr; }
                      Py_DECREF(item);  // still referenced by the type's __dict__
                      return item;
                    }
                    """),
            )



        # Define CMake options
        options = [
            # f"-DCMAKE_FIND_DEBUG_MODE=ON", # Enable debug mode
            f"-DCMAKE_TOOLCHAIN_FILE={conan_toolchain_path / 'conan_toolchain.cmake'}",
            # For the toolchain file this needs to be set
            f"-DCMAKE_POLICY_DEFAULT_CMP0091=NEW",
            # Boost_VERSION_STRING is set but Boost_LIB_VERSION is not set by conan.
            # Boost_LIB_VERSION is required by RDKit => Set manually
            f"-DBoost_LIB_VERSION={boost_lib_version}",
            # Select correct python 3 version
            f"-DPython3_ROOT_DIR={Path(sys.prefix)}",
            # RDKit uses the FindPython module (not FindPython3)since Release_2026_03_6
            f"-DPython_ROOT_DIR={Path(sys.prefix)}",
            # RDKit build flags
            "-DRDK_BUILD_INCHI_SUPPORT=ON",
            "-DRDK_BUILD_AVALON_SUPPORT=ON",
            "-DRDK_BUILD_PYTHON_WRAPPERS=ON",
            "-DRDK_BUILD_YAEHMOP_SUPPORT=ON",
            "-DRDK_BUILD_XYZ2MOL_SUPPORT=ON",
            "-DRDK_INSTALL_INTREE=OFF",
            "-DRDK_BUILD_CAIRO_SUPPORT=ON",
            "-DRDK_BUILD_FREESASA_SUPPORT=ON",
            # Disable system libs for finding boost
            "-DBoost_NO_SYSTEM_PATHS=ON",
            # build stuff
            f"-DCMAKE_INSTALL_PREFIX={rdkit_install_path}",
            "-DCMAKE_BUILD_TYPE=Release",
            # Speed up builds
            "-DRDK_BUILD_CPP_TESTS=OFF",
        ]

        if NANOBIND_ABI3:
            options += [
                "-DRDK_BUILD_BOOST_PYTHON_WRAPPERS=OFF",
                "-DRDK_BUILD_NANOBIND_WRAPPERS=ON",
            ]

        # Hide symbols that are not part of RDKit's public API. This needs the RecursiveLocker export patch applied above.
        if sys.platform != "win32":
            options += [
                "-DCMAKE_CXX_VISIBILITY_PRESET=hidden",
                "-DCMAKE_VISIBILITY_INLINES_HIDDEN=ON",
            ]

        # Modifications for Windows
        win_arm64 = "win_arm64" in os.environ.get("CIBW_BUILD", "")
        vcpkg_triplet = "arm64-windows" if win_arm64 else "x64-windows"
        vcpkg_path = cwd
        vcpkg_inc = vcpkg_path / "vcpkg_installed" / vcpkg_triplet / "include"
        vcpkg_lib = vcpkg_path / "vcpkg_installed" / vcpkg_triplet / "lib"

        if sys.platform == "win32":
            def to_win_path(pt: Path):
                return str(pt).replace("\\", "/")

            options += [
                # DRDK_INSTALL_STATIC_LIBS should be fixed in newer RDKit builds. Remove?
                "-DRDK_INSTALL_STATIC_LIBS=OFF",
                "-DRDK_INSTALL_DLLS_MSVC=ON",
            ]
            if win_arm64:
                # BitOps.cpp uses the x86-only __popcnt64 intrinsic under MSVC
                options += ["-DRDK_OPTIMIZE_POPCNT=OFF"]

            # Link cairo and freetype
            options += [
                f"-DCAIRO_INCLUDE_DIR={to_win_path(vcpkg_inc)}",
                f"-DCAIRO_LIBRARY_DIR={to_win_path(vcpkg_lib)}",
                f"-DFREETYPE_INCLUDE_DIRS={to_win_path(vcpkg_inc)}",
                f"-DFREETYPE_LIBRARY={to_win_path(vcpkg_lib / 'freetype.lib')}",
            ]

        # Modifications for MacOS all
        if sys.platform == "darwin":
            options += [
                "-DCMAKE_C_FLAGS=-Wno-implicit-function-declaration",
                # CATCH_CONFIG_NO_CPP17_UNCAUGHT_EXCEPTIONS because MacOS does not fully support C++17.
                '-DCMAKE_CXX_FLAGS="-Wno-implicit-function-declaration -DCATCH_CONFIG_NO_CPP17_UNCAUGHT_EXCEPTIONS"',
            ]

        # Modification for MacOS x86_64
        if "macosx_x86_64" in os.environ["CIBW_BUILD"]:
            options += [
                # macOS < 10.13 has a incomplete C++17 implementation
                # See https://github.com/kuelumbus/rdkit-pypi/pull/85 for a discussion
                f"-DCMAKE_OSX_DEPLOYMENT_TARGET={os.environ.get('MACOSX_DEPLOYMENT_TARGET', '10.15')}",
            ]

        # Modifications for MacOS arm64 (M1 hardware)
        if "macosx_arm64" in os.environ["CIBW_BUILD"]:
            options += [
                "-DRDK_OPTIMIZE_POPCNT=OFF",
                # Otherwise, cmake tries to link the system freetype
                # "-DFREETYPE_LIBRARY=/opt/homebrew/lib/libfreetype.dylib",
                # "-DFREETYPE_INCLUDE_DIRS=/opt/homebrew/include",
                # Arm64 build start with development target 11.0
                f"-DCMAKE_OSX_DEPLOYMENT_TARGET={os.environ.get('MACOSX_DEPLOYMENT_TARGET', '11.0')}",
                f"-DCMAKE_OSX_ARCHITECTURES=arm64",
                f"-DCMAKE_VERBOSE_MAKEFILE=ON" # Increase verbosity
            ]
            # for python 3.13+ macOS ARM64, 'CFLAGS', 'LDFLAGS', 'LDSHARED', 'BLDSHARED'  contains '-arch x86_64'
            #  see https://github.com/rdkit/rdkit/blob/498f57a4eb99a67d842cbc3f89f94b302f398a11/CMakeLists.txt#L376C59-L376C95
            # remove "-arch x86_64" from PYTHON_LDSHARED
            if any(cp in os.environ["CIBW_BUILD"] for cp in ("cp313", "cp314", "cp315")):
                for python_var in ("Python3_EXECUTABLE", "Python_EXECUTABLE"):
                    old = f'${{{python_var}}} -c "import sysconfig; print(sysconfig.get_config_var(\'LDSHARED\').lstrip().split(\' \', 1)[1])"'
                    new = f'${{{python_var}}} -c "import sysconfig; print(sysconfig.get_config_var(\'LDSHARED\').lstrip().split(\' \', 1)[1].replace(\'-arch x86_64\', \'\'))"'
                    replace_all("CMakeLists.txt", old, new)


        # Ninja on every platform.
        cmds = [
            f"cmake -S . -B build -G Ninja --debug-find-pkg=Python3 {' '.join(options)} ",
            "cmake --build build --config Release",
            "cmake --install build",
        ]

        # Define the rdkit_files path
        py_name = "python" + ".".join(map(str, sys.version_info[:2]))

        path_site_packages = rdkit_install_path / "lib" / py_name / "site-packages"
        if sys.platform == "win32":
            path_site_packages = rdkit_install_path / "Lib" / "site-packages"
        
        
        print("---- Conf vars", file=sys.stderr)
        print(sysconfig.get_paths(), file=sys.stderr)
        print(sysconfig.get_config_vars(), file=sys.stderr)
        print("---- Conf vars", file=sys.stderr)     


        print("!!! --- CMAKE build command and variables for RDKit", file=sys.stderr)
        print(cmds, file=sys.stderr)
        variables = {}
        print(variables, file=sys.stderr)

        # Run CMake and install RDKit
        [
            check_call(
                shlex.split(c, posix="win32" not in sys.platform),
                env=dict(os.environ, **variables),
            )
            for c in cmds
        ]

        # --- Copy libs to system path
        # While repairing the wheels, the built libs need to be copied to the platform wheels
        # Also, the libs needs to be accessible for building the stubs
        rdkit_lib_path = rdkit_install_path / "lib"
        boost_lib_path = conan_toolchain_path / "direct_deploy" / "boost" / "lib"
        boost_lib_path_bin_windows_only = conan_toolchain_path / "direct_deploy" / "boost" / "bin"

        cmds = []
        if "linux" in sys.platform:
            # Libs end with .so
            to_path = Path("/usr/local/lib")
            [copy_file(i, str(to_path)) for i in rdkit_lib_path.rglob("*.so*")]
            [copy_file(i, str(to_path)) for i in boost_lib_path.rglob("*.so*")]
            # musl's loader searches /usr/local/lib by default and Alpine's
            # ldconfig is a stub that exits non-zero
            import platform
            if platform.libc_ver()[0] == "glibc":
                cmds.append("ldconfig")

        elif "win32" in sys.platform:
            # Libs end with .dll
            # windows paths are case insensitive
            # C://libs is specified as search dir for repairing the wheel
            dll_paths = ["C://Windows//SYSWOW64", "C://Windows//System32", "C://libs"]
            for pt in dll_paths:
                to_path = Path(pt)
                to_path.mkdir(parents=True, exist_ok=True)
                [copy_file(i, str(to_path)) for i in rdkit_lib_path.rglob("*.dll")]
                [copy_file(i, str(to_path)) for i in rdkit_lib_path.rglob("*.pyd")]
                [copy_file(i, str(to_path)) for i in rdkit_lib_path.rglob("*.lib")]

                [copy_file(i, str(to_path)) for i in boost_lib_path.rglob("*.lib")]
                [
                    copy_file(i, str(to_path))
                    for i in boost_lib_path_bin_windows_only.rglob("*.dll")
                ]

                variables["PATH"] = os.environ["PATH"] + os.pathsep + str(to_path)

            # VCPKG DLLs (cairo, freetype, ...) live in bin/
            variables["PATH"] = os.pathsep.join(
                [os.environ["PATH"], str(to_path), str(vcpkg_path / "vcpkg_installed" / vcpkg_triplet / "bin")]
            )

        elif "darwin" in sys.platform:
            # Github actions
            to_path = Path("/Users/runner/work/lib")
            if "CIRRUS_CI" in os.environ:
                # on cirrus CI
                to_path = Path("/Users/admin/lib")

            # Make sure path exists?
            to_path.mkdir(parents=True, exist_ok=True)

            # Add path to DYLD_LIBRARY_PATH for generating stubs
            variables["DYLD_LIBRARY_PATH"] = str(to_path)

            # copy all boost and rdkit libs to one path
            [copy_file(i, str(to_path)) for i in rdkit_lib_path.rglob("*dylib")]
            [copy_file(i, str(to_path)) for i in boost_lib_path.rglob("*dylib")]

            # Strip local/debug symbols to reduce wheel size
            for f in to_path.glob("*dylib"):
                call(["strip", "-x", str(f)])

        # No stubs target for nanobind 
        if not NANOBIND_ABI3:
            cmds += [
                f"cmake --build build --config Release --target stubs -v",
            ]

        # rdkit-stubs require the site-package path to be in sys.path / PYTHONPATH
        variables["PYTHONPATH"] = (
            os.environ.get("PYTHONPATH", "") + os.pathsep + str(path_site_packages)
        )

        print(
            "!!! --- CMAKE build command and variables for building stubs",
            file=sys.stderr,
        )
        print(cmds, file=sys.stderr)
        print(variables, file=sys.stderr)

        [
            check_call(
                shlex.split(c, posix="win32" not in sys.platform),
                env=dict(os.environ, **variables),
            )
            for c in cmds
        ]

        # Print the stubs error file to rdkit-stubs/gen_rdkit_stubs.err
        stubs_error_file = (
            build_path / "rdkit" / "build" / "rdkit-stubs" / "gen_rdkit_stubs.err"
        )
        if not NANOBIND_ABI3:
            with open(stubs_error_file, "r") as fin:
                print(fin.read(), file=sys.stderr)
        else:
            # Inline .pyi stubs generated with nanobind.stubgen
            check_call(
                [sys.executable, str(cwd / "gen_nanobind_stubs.py"), str(path_site_packages / "rdkit")],
                env=dict(os.environ, **variables),
            )

        # Change directory here 
        os.chdir(str(cwd))

        # Copy RDKit and additional files to the wheel path
        # Modify RDPaths.py
        sed = "gsed" if sys.platform == "darwin" else "sed"
        call(
            [
                sed,
                "-i",
                "/_share =/c\_share = os.path.dirname(__file__)",  # noqa: W605
                f"{path_site_packages / 'rdkit'/ 'RDPaths.py'}",
            ]
        )

        # RDKit stubs directory
        dir_rdkit_stubs = path_site_packages / "rdkit-stubs"

        # Data directory
        rdkit_data_path = rdkit_install_path / "share" / "RDKit" / "Data"

        # Contrib directory
        rdkit_contrib_path = rdkit_install_path / "share" / "RDKit" / "Contrib"

        # Setuptools searches at this path for files to include
        wheel_path = Path(self.get_ext_fullpath(ext.name)).absolute().parent
        wheel_path.mkdir(exist_ok=True)

        # Copy RDMKit files to .../rdkit directory
        def _logpath(path, names):
            ignore_patterns
            print(f"In directory {path} copy files: {names}", file=sys.stderr)
            return ignore_patterns("*.pyc")(path, names)

        # Copy the RDKit stubs files to the rdkit-stubs wheels path
        if not NANOBIND_ABI3:
            copytree(dir_rdkit_stubs, wheel_path / "rdkit-stubs", ignore=_logpath)
        # Copy the Python files
        copytree(path_site_packages / "rdkit", wheel_path / "rdkit", ignore=_logpath)

        if sys.platform == "darwin":
            # Strip local/debug symbols from the RDKit extension modules (.so bundles)
            for f in (wheel_path / "rdkit").rglob("*.so"):
                call(["strip", "-x", str(f)])
        # Copy the data directory
        copytree(rdkit_data_path, wheel_path / "rdkit" / "Data", ignore=_logpath)
        # Copy the contrib directory
        copytree(rdkit_contrib_path, wheel_path / "rdkit" / "Contrib", ignore=_logpath)

        # Delete some large files from the Contrib folder
        # that are not necessary for running RDKit
        # See https://github.com/rdkit/rdkit/issues/5601
        _dir = wheel_path / "rdkit" / "Contrib" / "NIBRSubstructureFilters"
        rmtree(str(_dir / "examples"))
        (_dir / "FilterSet_NIBR2019_wPubChemExamples.html").unlink()
        (_dir / "filterExamples.png").unlink()

        _dir = wheel_path / "rdkit" / "Contrib" / "CalcLigRMSD"
        rmtree(str(_dir / "data"))
        rmtree(str(_dir / "figures"))
        (_dir / "Examples_CalcLigRMSD.ipynb").unlink()

        # Copy the license
        copy_file(str(license_file), str(wheel_path / "rdkit"))


setup(
    name="rdkit",
    version=version,
    description="A collection of chemoinformatics and machine-learning software written in C++ and Python",
    author="Christopher Kuenneth",
    author_email="chris@kuenneth.dev",
    url="https://github.com/kuelumbus/rdkit-pypi",
    project_urls={
        "RDKit": "http://rdkit.org/",
        "RDKit on Github": "https://github.com/rdkit/rdkit",
    },
    license="BSD-3-Clause",
    long_description=long_description,
    long_description_content_type="text/markdown",
    install_requires=[
        "numpy",
        "Pillow",
    ],
    ext_modules=[
        RDKit("rdkit", rdkit_tag=rdkit_tag),
    ],
    cmdclass=dict(build_ext=BuildRDKit),
    **(
        dict(
            python_requires=">=3.12",
            # Tags the wheel cp312-abi3-<platform>
            options={"bdist_wheel": {"py_limited_api": "cp312"}},
        )
        if NANOBIND_ABI3
        else {}
    ),
)
