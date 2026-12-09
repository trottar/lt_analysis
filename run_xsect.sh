#! /bin/bash

#
# Description:
# ================================================================
# Time-stamp: "2024-12-11 02:29:53 trottar"
# ================================================================
#
# Author:  Richard L. Trotta III <trotta@cua.edu>
#
# Copyright (c) trottar
#

# Runs a repo-local ltsep wrapper so batch jobs do not depend on upstream
# getPathDict.py calling os.getlogin() on worker nodes.
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REPO_ROOT="${SCRIPT_DIR}"
# Validate inherited selected controls before any mutable launcher operation.
PYTHONPATH="${REPO_ROOT}/src/utility${PYTHONPATH:+:${PYTHONPATH}}" python3 -B -c \
    'import sys; from background_config import resolve_joint_d_selection, validate_joint_d_launch_arguments; resolve_joint_d_selection(); validate_joint_d_launch_arguments(sys.argv[1:])' "$@" || exit 1
LTSEP_FIELDS_SCRIPT="${REPO_ROOT}/farm_env/print_ltsep_path_fields.py"
if [[ ! -f "${LTSEP_FIELDS_SCRIPT}" ]]; then
    REPO_ROOT="$(cd "${SCRIPT_DIR}/.." && pwd)"
    LTSEP_FIELDS_SCRIPT="${REPO_ROOT}/farm_env/print_ltsep_path_fields.py"
fi
PATHFILE_INFO="$(python3 "${LTSEP_FIELDS_SCRIPT}" "${REPO_ROOT}")"
path_rc=$?
if [[ "${path_rc}" -ne 0 || -z "${PATHFILE_INFO}" ]]; then
    echo "ERROR: failed to resolve ltsep paths via ${LTSEP_FIELDS_SCRIPT}" >&2
    exit 1
fi

# Split the string we get to individual variables, easier for printing and use later
VOLATILEPATH=`echo ${PATHFILE_INFO} | cut -d ','  -f1` # Cut the string on , delimitter, select field (f) 1, set variable to output of command
ANALYSISPATH=`echo ${PATHFILE_INFO} | cut -d ','  -f2`
HCANAPATH=`echo ${PATHFILE_INFO} | cut -d ','  -f3`
REPLAYPATH=`echo ${PATHFILE_INFO} | cut -d ','  -f4`
UTILPATH=`echo ${PATHFILE_INFO} | cut -d ','  -f5`
PACKAGEPATH=`echo ${PATHFILE_INFO} | cut -d ','  -f6`
OUTPATH=`echo ${PATHFILE_INFO} | cut -d ','  -f7`
ROOTPATH=`echo ${PATHFILE_INFO} | cut -d ','  -f8`
SKIMPATH=`echo ${PATHFILE_INFO} | cut -d ','  -f9`
REPORTPATH=`echo ${PATHFILE_INFO} | cut -d ','  -f10`
CUTPATH=`echo ${PATHFILE_INFO} | cut -d ','  -f11`
PARAMPATH=`echo ${PATHFILE_INFO} | cut -d ','  -f12`
SCRIPTPATH=`echo ${PATHFILE_INFO} | cut -d ','  -f13`
ANATYPE=`echo ${PATHFILE_INFO} | cut -d ','  -f14`
USER=`echo ${PATHFILE_INFO} | cut -d ','  -f15`
HOST=`echo ${PATHFILE_INFO} | cut -d ','  -f16`
SIMCPATH=`echo ${PATHFILE_INFO} | cut -d ','  -f17`
LTANAPATH=`echo ${PATHFILE_INFO} | cut -d ','  -f18`

# Flag definitions (flags: h)
while getopts 'h' flag; do
    case "${flag}" in
        h) 
        echo "--------------------------------------------------------------"
        echo "./run_xsect.sh -{flags} {variable arguments, see help}"
	echo
        echo "Description: Get the average kinematics per t,phi bin."
	echo "             Then find the unsep xsect for given kinematic."
        echo "--------------------------------------------------------------"
        echo
        echo "The following flags can be called for the heep analysis..."
        echo "    -h, help"
		echo "     Q2=arg1, W=arg2 ParticleType=arg3 POL=arg4 NumtBins=arg5 NumPhiBins=arg6 IterNum=arg7"
	echo
	echo " Avaliable Kinematics..."	
	echo "                      Q2=5p5, W=3p02"
	echo "                      Q2=4p4, W=2p74"
	echo "                      Q2=3p0, W=3p14"
	echo "                      Q2=3p0, W=2p32"
	echo "                      Q2=2p1, W=2p95"
	echo "                      Q2=0p5, W=2p40"
	echo "                      Q2=0p4, W=2p20 (Q2 = 0.38, pion only)"		
        exit 0
        ;;
	a) a_flag='true' ;;
        t) t_flag='true' ;;
        *) print_usage
        exit 1 ;;
    esac
done

Q2=$1
W=$2
echo "Q2 must be one of - [5p5 - 4p4 - 3p0 - 2p1 - 0p5- 0p4]"
echo "W must be one of - [3p02 - 2p74 - 3p14 - 2p32 - 2p95 - 2p40 - 2p20]"
if [[ -z "$1" || ! "$Q2" =~ 5p5|4p4|3p0|2p1|0p5|0p4 ]]; then # Check the 2nd argument was provided and that it's one of the valid options
    echo ""
    echo "I need a valid Q2..."
    while true; do
	echo ""
	read -p "Q2 must be one of - [5p5 - 4p4 - 3p0 - 2p1 - 0p5 - 0p4] - or press ctrl-c to exit : " Q2
	case $Q2 in
	    '');; # If blank, prompt again
	    '5p5'|'4p4'|'3p0'|'2p1'|'0p5'|'0p4') break;; # If a valid option, break the loop and continue
	esac
    done
fi
if [[ -z "$2" || ! "$W" =~ 3p02|2p74|3p14|2p32|2p95|2p40|2p20 ]]; then # Check the 3rd argument was provided and that it's one of the valid options
    echo ""
    echo "I need a valid W..."
    while true; do
	echo ""
	read -p "W must be one of - [3p02 - 2p74 - 3p14 - 2p32 - 2p95 - 2p40 - 2p20] - or press ctrl-c to exit : " W
	case $W in
	    '');; # If blank, prompt again
	    '3p02'|'2p74'|'3p14'|'2p32'|'2p95'|'2p40'|'2p20') break;; # If a valid option, break the loop and continue
	esac
    done
fi

ParticleType=$3
POL=$4

NumtBins=$5
NumPhiBins=$6
IterNum=$7

if [[ -z "$IterNum" ]]; then
    IterNum=0
fi

##############
# HARD CODED #
##############

if [[ $Q2 = "5p5" && $W = "3p02" ]]; then
    LOEPS=0.1838
    HIEPS=0.5291
fi

if [[ $Q2 = "4p4" && $W = "2p74" ]]; then
    LOEPS=0.4805
    HIEPS=0.7148
fi

if [[ $Q2 = "3p0" && $W = "3p14" ]]; then
    LOEPS=0.3935
    HIEPS=0.6668
fi

if [[ $Q2 = "3p0" && $W = "2p32" ]]; then
    LOEPS=0.5736
    HIEPS=0.8791
fi

if [[ $Q2 = "2p1" && $W = "2p95" ]]; then
    LOEPS=0.2477
    HIEPS=0.7864
fi

if [[ $Q2 = "0p5" && $W = "2p40" ]]; then
    LOEPS=0.4515
    HIEPS=0.6979
fi


if [[ $Q2 = "0p4" && $W = "2p20" ]]; then
    LOEPS=0.2860
    HIEPS=0.7810
fi


##############
##############
##############

echo
echo "---------------------------------------------------------"
echo
echo "Finding unesp xsect for Q2=${Q2}, W=${W}  setting..."
echo
echo "                        LOEPS = ${LOEPS}"
echo "                        HIEPS = ${HIEPS}"
echo
echo "---------------------------------------------------------"
echo

# Replace p with '.'
Q2=${Q2//p/.}
W=${W//p/.}

cd "${LTANAPATH}/src/"
if [[ "${LT_ANALYSIS_ESTIMATOR:-legacy}" == "joint_d" ]]; then
    python3 average_kinematics.py "${ParticleType}" "${POL}" "${Q2}" "${W}" "${LOEPS}" "${HIEPS}" || exit 1
    python3 average_ratios.py "${ParticleType}" "${POL}" "${Q2}" "${W}" "${LOEPS}" "${HIEPS}" || exit 1
    gfortran -o calc_xsect calc_xsect.f || exit 1
    python3 calc_xsect.py "${ParticleType}" "${POL}" "${Q2}" "${W}" "${LOEPS}" "${HIEPS}" || exit 1
    cd "${LTANAPATH}/src/models/" || exit 1
    python3 lt_2D_fit.py "${ParticleType}" "${POL}" "${Q2//./p}" "${W//./p}" "${LOEPS}" "${HIEPS}" || exit 1
    exit 0
fi
echo
echo "Compiling average_kinematics.f..."
eval "gfortran -o average_kinematics average_kinematics.f"
# Check the exit status of the Fortran script
if [ $? -ne 0 ]; then
    echo
    echo
    echo "2 ERROR: Fortran script failed!"
    echo "       See error above..."
    exit 1
fi
echo
echo "Running average_kinematics..."
# RedHat7
#./average_kinematics.expect ${ParticleType} ${POL} ${Q2} ${W} ${LOEPS} ${HIEPS}
# Alma9
python3 average_kinematics.py ${ParticleType} ${POL} ${Q2} ${W} ${LOEPS} ${HIEPS}

echo
echo "Compiling average_ratios.f..."
eval "gfortran -o average_ratios average_ratios.f"
# Check the exit status of the Fortran script
if [ $? -ne 0 ]; then
    echo
    echo
    echo "2 ERROR: Fortran script failed!"
    echo "       See error above..."
    exit 1
fi
echo
echo "Running average_ratios..."
# RedHat7
#./average_ratios.expect ${ParticleType} ${POL} ${Q2} ${W} ${LOEPS} ${HIEPS}
# Alma9
python3 average_ratios.py ${ParticleType} ${POL} ${Q2} ${W} ${LOEPS} ${HIEPS}

echo
echo
echo "Checking ratios..."
python3 check_ratios.py ${ParticleType} ${POL} ${Q2} ${W} ${LOEPS} ${HIEPS}

echo
echo "Compiling calc_xsect.f..."
eval "gfortran -o calc_xsect calc_xsect.f"
# Check the exit status of the Fortran script
if [ $? -ne 0 ]; then
    echo
    echo
    echo "2 ERROR: Fortran script failed!"
    echo "       See error above..."
    exit 1
fi
echo
echo "Running calc_xsect..."
# RedHat7
#./calc_xsect.expect ${ParticleType} ${POL} ${Q2} ${W} ${LOEPS} ${HIEPS}
# Alma9
python3 calc_xsect.py ${ParticleType} ${POL} ${Q2} ${W} ${LOEPS} ${HIEPS}

# Replace p with '.'
Q2=${Q2//./p}
W=${W//./p}

KIN="Q${Q2}W${W}"

cd "${LTANAPATH}/src/models/"
echo "LT Sep Starting..."
python3 lt_2D_fit.py ${ParticleType} ${POL} ${Q2} ${W} ${LOEPS} ${HIEPS}
# Check the exit status of the Python script
if [ $? -ne 0 ]; then
    echo
    echo
    echo "2 ERROR: Python script failed!"
    echo "       See error above..."
    exit 1
fi

echo
echo
echo "Generating xsect plots..."
echo "[XSECT SUPPORT][run_xsect] IterNum=${IterNum} Q2=${Q2} W=${W} ParticleType=${ParticleType} KIN=${KIN}"
# Define input and output file names
OutUnsepxsectsFilename="${ParticleType}_xsects_${KIN}"
cd "${LTANAPATH}/src/plotting/"
python3 plot_xsects.py ${ParticleType} ${POL} ${Q2} ${W} ${LOEPS} ${HIEPS} ${NumtBins} ${NumPhiBins} ${KIN} ${OutUnsepxsectsFilename} ${IterNum}
# Check the exit status of the Python script
if [ $? -ne 0 ]; then
    echo
    echo
    echo "2 ERROR: Python script failed!"
    echo "       See error above..."
    exit 1
fi

echo "LTSep Complete!"
