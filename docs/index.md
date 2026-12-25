# Josaic - Superconducting Circuit Simulator

This is the manual of [Josaic](https://github.com/ZoomingGuy2/Josaic), a fork of
[JoSIM](https://github.com/JoeyDelp/JoSIM) with a faster engine. Netlists, options and output files are
those of JoSIM 3.1, and so is most of this manual: what it says about JoSIM applies to Josaic too. The pages
[Runtime and Memory](performance.md) and [Accuracy](accuracy.md) describe what is different.

Downloads are available from [GitHub Releases](https://github.com/ZoomingGuy2/Josaic/releases).
For source builds, see [Building JoSIM](DEVELOPMENT.md). The
[changelog](https://github.com/ZoomingGuy2/Josaic/blob/master/CHANGELOG.md) lists the changes in each version.

JoSIM 3.1 added capacitor initial voltages, `BETA_C` for constant-resistance
junctions and quadratic nonlinear inductors. The
[release notes](releases/v3.1.0.md) describe the new inputs and their limits.
C++ applications must be rebuilt with matching headers and libraries.

## Introduction

JoSIM was developed under IARPA contract SuperTools(via the U.S. Army Research Office grant W911NF-17-1-0120). JoSIM is a analogue circuit simulator with SPICE syntax input that has inherent support for the superconducting Josephson junction element.

JoSIM is meant to function as an alternative to the simulators such as JSIM[^1] and WRspice[^2]. JoSIM is written in modern C++ and is fully customizable and extendable to offer support for improved superconducting elements as well better approximations to the Josephson effect in superconducting materials.

A *.cir* file containing a SPICE syntax circuit netlist is provided as input. The circuit netlist, given appropriate input excitations can then be simulated through transient analysis. Results of this simulation can be dumped to standard output or saved in various formats such as a comma separated value (*.csv*) file.

Below is a macro overview of the process performed by JoSIM. This is very basic and is discussed in further detail in the [Technical Discussion](tech_disc.md) section of the documentation.

<center><img src="img/josim_macro.svg" alt="JoSIM Macro Overview" style="width:600px;" /></center>


## Project layout

The JoSIM repository has the following layout. A quick description shows the purpose of the various files and folders.

    cmake   			# CMake scripts.
    docs/
        index.md		# The documentation homepage.
        ...      		# Other markdown pages, images and other files.
    include/
        JoSIM			# JoSIM header files.
    scripts				# Some Python3 scripts to automate testing and plotting
    tools				# Build, test and circuit-sweep helpers.
    build/				# Generated builds and documentation (ignored).
    artifacts/			# Generated test results (ignored).
    src/
        ...				# JoSIM source files.
    test				# Folder containing various examples.
    README.md			# Basic readme to get the user going.
    LICENSE				# License that governs use of JoSIM.
    CMakeLists.txt		# Configuration to compile code.
    ...					# Other configuration files and scripts.

## Getting started

Download and extract the archive for your operating system and architecture from
[GitHub Releases](https://github.com/ZoomingGuy2/Josaic/releases). The executable is
in `bin/`. Add that directory to your `PATH`, or invoke the executable by its
full path. The archive includes the C++ library and headers.

For example, from the repository root with a local build:

```bash
build/dev/josaic -o build/example.csv test/ex_dcsfq_jtl_sink.cir
```

On multi-configuration Windows builds the executable is under
`build/dev/Release/`. See [Example Usage](ex_usage.md) and the
[Syntax Guide](syntax.md) for netlists, analysis modes and output options.

To compile and test from source, follow [Developing JoSIM](DEVELOPMENT.md).
The [release procedure](RELEASE_POLICY.md) describes binary targets, runtime
requirements and packaging.

Further guides:

- [Gate-controlled junctions](gate_junctions.md)
- [Noise sources](noise_sources.md)

#### TimeEx and other tools

Some tools, such as TimEx, start a program called *josim*, and scripts written for JoSIM start *josim-cli*. The program of Josaic is called *josaic*. It has the same options and does not depend on its name, so you can give such a tool a link with the name that it expects.

Under Unix systems a symbolic link can be established through:

```bash
sudo ln -s /usr/local/bin/josaic /usr/local/bin/josim
```

Where the first path is the source and the second is the destination. If *josaic* is updated *josim* will reflect this since the symbolic link simply makes *josaic* obtainable through another name.

On Windows it is best to make a copy of *josaic.exe* with the other name.

### License

JoSIM is governed by the MIT license, which is a very permissive license that allows anyone to redistribute the source as well as commercialize it without repercussions. The MIT license allows use of this software within proprietary software as long as all copies of the licensed software includes a copy of the MIT license as well as the copyright notice.

[^1]: E. S. Fang and T. Van Duzer, "A Josephson integrated circuit simulator (JSIM) for superconductive electronics application," in *Extended Abstracts of 1989 Intl. Superconductivity Electronics Conf. (ISEC '89)*, Tokyo, Japan: JSAP, pp. 407-410, 1989
[^2]: S. R. Whiteley, "WRspice Circuit Simulator" by *Whiteley Research Incorporated*. http://www.wrcad.com/wrspice.html
