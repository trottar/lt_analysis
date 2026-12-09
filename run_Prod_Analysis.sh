#! /bin/bash

# Runs a repo-local ltsep wrapper so batch jobs do not depend on upstream
# getPathDict.py calling os.getlogin() on worker nodes.
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REPO_ROOT="${SCRIPT_DIR}"
# Validate inherited selected controls before any mutable launcher operation.
PYTHONPATH="${REPO_ROOT}/src/utility${PYTHONPATH:+:${PYTHONPATH}}" python3 -B -c \
    'import sys; from background_config import resolve_joint_d_selection, validate_joint_d_launch_arguments; resolve_joint_d_selection(); validate_joint_d_launch_arguments(sys.argv[1:])' "$@" || exit 1
if [[ -n "${LT_ANALYSIS_PION_HIGH_EPSILON_COMPARISON:-}" ]]; then
    if [[ "${LT_ANALYSIS_PION_HIGH_EPSILON_COMPARISON}" != "1" || "$#" != 3 || "$1" != "-d" || "$2" != "4p4" || "$3" != "2p74" ]]; then
        echo "ERROR: high-epsilon comparison requires the private owner and exact -d 4p4 2p74 invocation." >&2
        exit 1
    fi
    PYTHONPATH="${REPO_ROOT}${PYTHONPATH:+:${PYTHONPATH}}" python3 -B -c \
        'import sys; from testing.run_pion_t_template_comparison_gate import validate_high_launch; validate_high_launch(sys.argv[1])' "${REPO_ROOT}" || exit 1
fi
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

normalize_ltsep_dir() {
    local base_dir="$1"
    local leaf="${ANATYPE}LT"
    if [[ "${base_dir}" == *"/Analysis/${leaf}" ]]; then
        printf '%s\n' "${base_dir}"
    elif [[ "${base_dir}" == *"/${leaf}" ]]; then
        printf '%s\n' "${base_dir}"
    elif [[ "${base_dir}" == *"/Analysis/None"* ]]; then
        printf '%s\n' "${base_dir/Analysis\/None/Analysis\/${leaf}}"
    elif [[ "${base_dir}" == *"None"* ]]; then
        printf '%s\n' "${base_dir/None/Analysis\/${leaf}}"
    elif [[ "${base_dir}" == *"/Analysis" ]]; then
        printf '%s\n' "${base_dir}/${leaf}"
    elif [[ "${base_dir}" == *"/Skim_ROOTfiles" ]]; then
        printf '%s\n' "${base_dir}/Analysis/${leaf}"
    else
        printf '%s\n' "${base_dir}/Analysis/${leaf}"
    fi
}

resolve_real_path() {
    local input_path="$1"
    local resolved_path=""
    if resolved_path="$(readlink -f -- "${input_path}" 2>/dev/null)" && [[ -n "${resolved_path}" ]]; then
        printf '%s\n' "${resolved_path}"
    else
        printf '%s\n' "${input_path}"
    fi
}

build_skim_output_root() {
    local base_path="${1%/}"
    if [[ "${base_path}" == *"/Skim_ROOTfiles/"* ]]; then
        printf '%s/Skim_ROOTfiles\n' "${base_path%%/Skim_ROOTfiles/*}"
    elif [[ "${base_path}" == *"/Skim_ROOTfiles" ]]; then
        printf '%s\n' "${base_path}"
    else
        printf '%s\n' "${base_path}"
    fi
}

path_is_mss_like() {
    local candidate="$1"
    case "${candidate}" in
        /mss/*|/w/mss/*)
            return 0
            ;;
        *)
            return 1
            ;;
    esac
}

resolve_local_skim_root() {
    local base_path="$1"
    local util_skim_root="${UTILPATH%/}/Skim_ROOTfiles"
    local volatile_skim_root="${VOLATILEPATH%/}/Skim_ROOTfiles"
    local fallback_root=""
    local resolved=""

    if [[ -L "${util_skim_root}" || -d "${util_skim_root}" ]]; then
        resolved="$(resolve_real_path "${util_skim_root}")"
        if ! path_is_mss_like "${resolved}"; then
            printf '%s\n' "${resolved}"
            return 0
        fi
    fi

    resolved="$(resolve_real_path "${volatile_skim_root}")"
    if ! path_is_mss_like "${resolved}"; then
        printf '%s\n' "${resolved}"
        return 0
    fi

    fallback_root="$(build_skim_output_root "${base_path}")"
    resolved="$(resolve_real_path "${fallback_root}")"
    printf '%s\n' "${resolved}"
    return 0
}

build_skim_output_dir() {
    local base_path="$1"
    local skim_root=""
    skim_root="$(resolve_local_skim_root "${base_path}")"
    printf '%s\n' "$(normalize_ltsep_dir "${skim_root}")"
}

build_background_sample_base() {
    local repo_base="${LTANAPATH}/background_samples/OUTPUTS"
    local volatile_base="${VOLATILEPATH}/OUTPUT/Analysis/${ANATYPE}LT/background_samples"

    if [[ -L "${repo_base}" || -d "${repo_base}" ]]; then
        printf '%s\n' "${repo_base}"
    else
        printf '%s\n' "${volatile_base}"
    fi
}

sigma0_external_environment_variable() {
    local phi_setting="$1"
    local epsilon="$2"
    local phi_upper epsilon_upper

    case "${phi_setting}" in
        Right|Left|Center)
            phi_upper="$(printf '%s' "${phi_setting}" | tr '[:lower:]' '[:upper:]')"
            ;;
        *)
            echo "ERROR: unknown K-Sigma0 phi setting ${phi_setting}" >&2
            return 1
            ;;
    esac
    case "${epsilon}" in
        low|high)
            epsilon_upper="$(printf '%s' "${epsilon}" | tr '[:lower:]' '[:upper:]')"
            ;;
        *)
            echo "ERROR: K-Sigma0 EPSSET must be low or high; received ${epsilon}" >&2
            return 1
            ;;
    esac
    printf 'LT_BG_SIGMA0_%s_%s_ROOT\n' "${phi_upper}" "${epsilon_upper}"
}

report_external_sigma0_sources() {
    local epsilon="$1"
    local phi_setting environment_variable configured_root

    for phi_setting in Right Left Center; do
        environment_variable="$(sigma0_external_environment_variable "${phi_setting}" "${epsilon}")" || return 1
        configured_root="${!environment_variable:-}"
        printf 'K-Sigma0 external source: EPSSET=%s phi=%s env=%s configured=%s path=%s\n' \
            "${epsilon}" "${phi_setting}" "${environment_variable}" \
            "$([[ -n "${configured_root}" ]] && printf 'true' || printf 'false')" \
            "${configured_root:-None}"
    done
}

path_is_within_worktree() {
    local candidate_path="${1%/}"
    local worktree_root="${2%/}"
    [[ "${candidate_path}" == "${worktree_root}" || "${candidate_path}" == "${worktree_root}/"* ]]
}

validate_external_sigma0_paths_before_cleanup() {
    local worktree_root epsilon phi_setting environment_variable configured_root resolved_root

    worktree_root="$(resolve_real_path "${LTANAPATH}")"
    for epsilon in low high; do
        for phi_setting in Right Left Center; do
            environment_variable="$(sigma0_external_environment_variable "${phi_setting}" "${epsilon}")" || return 1
            configured_root="${!environment_variable:-}"
            [[ -z "${configured_root}" ]] && continue

            resolved_root="$(resolve_real_path "${configured_root}")"
            # readlink may leave a missing relative path untouched; treat it as
            # repository-relative so an in-tree configured source is still
            # protected before the destructive cleanup.
            if [[ "${resolved_root}" != /* ]]; then
                resolved_root="$(resolve_real_path "${worktree_root}/${resolved_root}")"
            fi
            if path_is_within_worktree "${resolved_root}" "${worktree_root}"; then
                echo "ERROR: refusing git clean -fdx because ${environment_variable} points inside the repository" >&2
                echo "  configured path: ${configured_root}" >&2
                echo "  resolved path: ${resolved_root}" >&2
                echo "  repository root: ${worktree_root}" >&2
                return 1
            fi
        done
    done
}

export_background_sample_paths() {
    local q2="$1"
    local w="$2"
    local eps_token="$3"
    local base_dir background background_upper background_dir phi phi_upper sample_name sample_base var_name

    base_dir="$(build_background_sample_base)"

    export LT_BG_SAMPLE_BASE="${base_dir}"
    export LT_BG_SAMPLE_Q2="${q2}"
    export LT_BG_SAMPLE_W="${w}"
    export LT_BG_SAMPLE_EPSILON="${eps_token}"

    for background in neutron delta sidis; do
        background_upper="$(printf '%s' "${background}" | tr '[:lower:]' '[:upper:]')"
        background_dir="${base_dir}/${background}"
        for phi in right left center; do
            phi_upper="$(printf '%s' "${phi}" | tr '[:lower:]' '[:upper:]')"
            sample_name="Prod_Coin_Q${q2}W${w}${phi}_${eps_token}e"
            sample_base="${background_dir}/${sample_name}"

            printf -v var_name 'LT_BG_%s_%s_BASE' "${background_upper}" "${phi_upper}"
            export "${var_name}=${sample_base}"
            printf -v var_name 'LT_BG_%s_%s_ROOT' "${background_upper}" "${phi_upper}"
            export "${var_name}=${sample_base}.root"
            printf -v var_name 'LT_BG_%s_%s_HIST' "${background_upper}" "${phi_upper}"
            export "${var_name}=${sample_base}.hist"
            printf -v var_name 'LT_BG_%s_%s_GEN' "${background_upper}" "${phi_upper}"
            export "${var_name}=${sample_base}.gen"
            printf -v var_name 'LT_BG_%s_%s_GENI' "${background_upper}" "${phi_upper}"
            export "${var_name}=${sample_base}.geni"
            printf -v var_name 'LT_BG_%s_%s_RANDOM_STATE' "${background_upper}" "${phi_upper}"
            export "${var_name}=${sample_base}_start_random_state.dat"
        done
    done

    # K-Sigma0 remains an external, setting-specific input.  Report the exact
    # authoritative variables without synthesizing or exporting a path.
    report_external_sigma0_sources "${eps_token}"
}

# Keep the established merge owner for both the kaon population and its
# physical-pion controls. Selected run membership must cover both populations.
merge_production_inputs() {
    python3 mergeRootFiles.py "$@" || return $?
    if [[ "${LT_ANALYSIS_ESTIMATOR:-legacy}" == "joint_d" && "$7" == "kaon" ]]; then
        python3 mergeRootFiles.py "$1" "$2" "$3" "${4//Kaon/Pion}" "${5/_kaon_/_pion_}" "$6" pion "${8/_kaon_/_pion_}" || return $?
    fi
}

# Validate the actual producer result against the newly merged run inventory
# before any charge summing or subtraction; ordinary callers keep the same IO.
find_production_effective_charge() {
    if [[ "${LT_ANALYSIS_ESTIMATOR:-legacy}" != "joint_d" ]]; then
        python3 findEffectiveCharge.py "$1" "$2" "$3" "$4"
        return $?
    fi
    local charge_payload
    charge_payload=$(python3 findEffectiveCharge.py "$1" "$2" "$3" "$4") || return $?
    printf '%s\n' "${charge_payload}" | PYTHONPATH="${REPO_ROOT}/src/utility${PYTHONPATH:+:${PYTHONPATH}}" python3 -B -c \
        'import sys; from background_config import bind_joint_d_effective_charge; bind_joint_d_effective_charge(sys.argv[1],sys.argv[2],sys.argv[3],sys.stdin.read())' "$5" "$2" "$3" || return $?
    printf '%s\n' "${charge_payload}"
}

SKIM_OUTPUT_DIR="$(normalize_ltsep_dir "${SKIMPATH}")"
mkdir -p "${SKIM_OUTPUT_DIR}"
mkdir -p "${OUTPATH}"

# Flag definitions (flags: h, c, i, p, a, d)
while getopts 'hci:pad' flag; do
    case "${flag}" in
        h) 
        echo "--------------------------------------------------------------"
        echo "./run_Prod_Analysis.sh -{flags} {variable arguments, see help}"
	echo
        echo "Description: Plots data vs simc"
        echo "--------------------------------------------------------------"
        echo
        echo "The following flags can be called for the heep analysis..."
	echo "    Q2=arg1, W=arg2"
        echo "    -h, help"
        echo "    -c, combine all runs for each setting"
	echo "    -iN, 'N' iterations of SIMC to find proper weight"
	echo "    -p, specify particle type (kaon, pion, or proton). Otherwise runs for default (i.e., kaon)."
	echo "    -a, run automated iteration algorithm (uses -i flag internally)."
	echo "    -d, fast kaon debug mode for all available low-epsilon settings; stop before full high-epsilon processing."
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
	c) c_flag='true' ;;
	i) i_flag='true'
	   iterations=${OPTARG} ;;
	p) p_flag='true' ;;
	a) a_flag='true' ;;
	d) d_flag='true' ;;
        *) print_usage
        exit 1 ;;
    esac
done

# Selected run membership must be observed at the combine owner and matched
# to actual charge contributors. Reuse ordinary combine, including without -c.
# Keep c_flag exclusive to the explicit option: it also selects argument slots.
merge_requested="${c_flag:-false}"
if [[ "${LT_ANALYSIS_ESTIMATOR:-legacy}" == "joint_d" && "${i_flag:-false}" != "true" && "${a_flag:-false}" != "true" ]]; then
    merge_requested='true'
fi

# - `date` is a command that prints or sets the system date and time.
# - `+%H` extracts the hour in 24-hour format.
# - `+%M` extracts the minute.
# - `+%S` extracts the second.
# - `+%Y` extracts the year.
# - `+%B` extracts the full month name.
# - `%d` extracts the day of the month.
formatted_date=$(date +%Y%B%d_H%HM%MS%S)

##############
# HARD CODED #
##############

DEBUG="False" # Flag for no plot splash
#DEBUG="True" # Flag for plot splash

# Analysis ranges, bin counts, MM limits, and automated ratio policy are
# resolved by src/utility/background_config.py.  The legacy positional slots
# remain only as this explicit sentinel during the compatibility migration.
ANALYSIS_CONFIG_SENTINEL="__CONFIG__"

if [[ $p_flag != "true" ]]; then
    ParticleType="kaon"
    #ParticleType="pion"
else
    echo "Please select a particle type..."
    while true; do
	echo ""
	read -p "Particle type must be one of - [kaon - pion - proton] - or press ctrl-c to exit : " ParticleType
	case $ParticleType in
	    '');; # If blank, prompt again
	    'kaon'|'pion'|'proton') break;; # If a valid option, break the loop and continue
	esac
    done
fi

if [[ $d_flag = "true" && $ParticleType != "kaon" ]]; then
    echo "ERROR: -d debug mode supports only kaon full-analysis execution."
    exit 1
fi


# Clean all untracked files and recreate symlinks
if [[ $i_flag != "true" && $a_flag != "true" ]]; then
    if ! validate_external_sigma0_paths_before_cleanup; then
        exit 1
    fi
    if [[ $d_flag != "true" ]]; then
        git clean -fdx
    fi
    ./set_SymLinks.sh $ParticleType
fi

# Efficiency csv file
#EffData="coin_production_Prod_efficiency_data_2022_12_05.csv"
#EffData="coin_production_Prod_efficiency_data_2022_12_30.csv"
#EffData="coin_production_Prod_efficiency_data_2023_01_01.csv"
#EffData="coin_production_Prod_efficiency_data_2023_12_18.csv"
#EffData="coin_production_Prod_efficiency_data_2024_01_11.csv"
#EffData="coin_production_Prod_efficiency_data_2024_01_14.csv"
EffData="coin_production_coin_efficiency_data_2026_04_23.csv"
#EffData="coin_production_Prod_efficiency_data_2024_09_17.csv" # Q2=0.38, pion
##############
##############
##############

declare -a EPS=("low" "high")
for j in "${EPS[@]}"
do
    # When any flag is used then the user input changes argument order
    if [[ $i_flag = "true" || $p_flag = "true" || $c_flag = "true" || $a_flag = "true" || $d_flag = "true" ]]; then

	EPSILON=$j
	Q2=$2
	W=$3
	echo "Q2 must be one of - [5p5 - 4p4 - 3p0 - 2p1 - 0p5 - 0p4]"
	echo "W must be one of - [3p02 - 2p74 - 3p14 - 2p32 - 2p95 - 2p40 - 2p20]"
	if [[ -z "$2" || ! "$Q2" =~ 5p5|4p4|3p0|2p1|0p5|0p4 ]]; then # Check the 2nd argument was provided and that it's one of the valid options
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
	if [[ -z "$3" || ! "$W" =~ 3p02|2p74|3p14|2p32|2p95|2p40|2p20 ]]; then # Check the 3rd argument was provided and that it's one of the valid options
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

    else

	EPSILON=$j
	Q2=$1
	W=$2
	echo "Q2 must be one of - [5p5 - 4p4 - 3p0 - 2p1 - 0p5 - 0p4]"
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
    fi

    # When analysis flag is used then the analysis script (Analysed_Prod.py)
    # will create a new root file per run number which are combined using hadd
    if [[ $merge_requested = "true" ]]; then
	
	# Function that calls python script to grab run numbers
	grab_runs () {
	    RunList=$1
	    # Location of list of run lists
	    INPDIR="${UTILPATH}/run_list/${ANATYPE}LT/${RunList}"
	    if [[ -e $INPDIR ]]; then
		cd "${LTANAPATH}/src/setup"
		RunNumArr=$(python3 getRunNumbers.py $INPDIR)
		echo $RunNumArr
	    else
		exit
	    fi
	}
	
	echo
	echo "---------------------------------------------------------"
	echo
	echo "Combining data for Q2=${Q2}, W=${W}, ${EPSILON} setting..."
	echo
	echo "---------------------------------------------------------"
	echo
	
	data_right_tmp=()
	data_left_tmp=()
	data_center_tmp=()
	dummy_right_tmp=()
	dummy_left_tmp=()
	dummy_center_tmp=()
	# Get run numbers for left, right, and, center settings
	declare -a PHI=("RIGHT" "LEFT" "CENTER")
	for i in "${PHI[@]}"
	do
	    ##############
	    # HARD CODED #
	    ##############
	    if [[ $Q2 = "5p5" && $W = "3p02" ]]; then
		if [[ $i = "RIGHT" ]]; then
		    # Define run list based off kinematics selected
		    file_right_dummy="Q5p5W3p02right_${EPSILON}e_dummy"
		    file_right="Q5p5W3p02right_${EPSILON}e"
		    echo "Reading in run numbers for right file ${file_right_dummy}..."
		    # Converts python output to bash array
		    IFS=', ' read -r -a dummy_right_tmp <<< "$( grab_runs ${file_right_dummy} )"             # RIGHT, Q2=5p5, W=3p02
		    echo "Dummy Run Numbers: [${dummy_right_tmp[@]}]"
		    echo
		    echo "Reading in run numbers for right file ${file_right}..."
		    IFS=', ' read -r -a data_right_tmp <<< "$( grab_runs ${file_right} )"             # RIGHT, Q2=5p5, W=3p02
		    echo "Data Run Numbers: [${data_right_tmp[@]}]"
		    echo
		elif [[ $i = "LEFT" ]]; then
		    file_left_dummy="Q5p5W3p02left_${EPSILON}e_dummy"
		    file_left="Q5p5W3p02left_${EPSILON}e"
		    echo "Reading in run numbers for left file ${file_left_dummy}..."
		    IFS=', ' read -r -a dummy_left_tmp <<< "$( grab_runs ${file_left_dummy} )"             # LEFT, Q2=5p5, W=3p02
		    echo "Dummy Run Numbers: [${dummy_left_tmp[@]}]"
		    echo
		    echo "Reading in run numbers for left file ${file_left}..."
		    IFS=', ' read -r -a data_left_tmp <<< "$( grab_runs ${file_left} )"		 # LEFT, Q2=5p5, W=3p02
		    echo "Data Run Numbers: [${data_left_tmp[@]}]"
		    echo
		elif [[ $i = "CENTER" ]]; then
		    file_center_dummy="Q5p5W3p02center_${EPSILON}e_dummy"
		    file_center="Q5p5W3p02center_${EPSILON}e"
		    echo "Reading in run numbers for center file ${file_center_dummy}..."
		    IFS=', ' read -r -a dummy_center_tmp <<< "$( grab_runs ${file_center_dummy} )"             # CENTER, Q2=5p5, W=3p02
		    echo "Dummy Run Numbers: [${dummy_center_tmp[@]}]"
		    echo
		    echo "Reading in run numbers for center file ${file_center}..."
		    IFS=', ' read -r -a data_center_tmp <<< "$( grab_runs ${file_center} )"		 # CENTER, Q2=5p5, W=3p02
		    echo "Data Run Numbers: [${data_center_tmp[@]}]"
		    echo
		fi
		LOEPS=0.1838
		HIEPS=0.5291
		KIN="Q5p5W3p02_${EPSILON}e"
	    fi

	    if [[ $Q2 = "4p4" && $W = "2p74" ]]; then
		if [[ $i = "RIGHT" ]]; then
		    file_right_dummy="Q4p4W2p74right_${EPSILON}e_dummy"
		    file_right="Q4p4W2p74right_${EPSILON}e"
		    echo "Reading in run numbers for right file ${file_right_dummy}..."
		    IFS=', ' read -r -a dummy_right_tmp <<< "$( grab_runs ${file_right_dummy} )"             # RIGHT, Q2=4p4, W=2p74
		    echo "Dummy Run Numbers: [${dummy_right_tmp[@]}]"
		    echo
		    echo "Reading in run numbers for right file ${file_right}..."
		    IFS=', ' read -r -a data_right_tmp <<< "$( grab_runs ${file_right} )"		 # RIGHT, Q2=4p4, W=2p74
		    echo "Data Run Numbers: [${data_right_tmp[@]}]"
		    echo
		elif [[ $i = "LEFT" ]]; then
		    file_left_dummy="Q4p4W2p74left_${EPSILON}e_dummy"
		    file_left="Q4p4W2p74left_${EPSILON}e"
		    echo "Reading in run numbers for left file ${file_left_dummy}..."
		    IFS=', ' read -r -a dummy_left_tmp <<< "$( grab_runs ${file_left_dummy} )"             # LEFT, Q2=4p4, W=2p74
		    echo "Dummy Run Numbers: [${dummy_left_tmp[@]}]"
		    echo
		    echo "Reading in run numbers for left file ${file_left}..."
		    IFS=', ' read -r -a data_left_tmp <<< "$( grab_runs ${file_left} )"		 # LEFT, Q2=4p4, W=2p74
		    echo "Data Run Numbers: [${data_left_tmp[@]}]"
		    echo
		elif [[ $i = "CENTER" ]]; then
		    file_center_dummy="Q4p4W2p74center_${EPSILON}e_dummy"
		    file_center="Q4p4W2p74center_${EPSILON}e"
		    echo "Reading in run numbers for center file ${file_center_dummy}..."
		    IFS=', ' read -r -a dummy_center_tmp <<< "$( grab_runs ${file_center_dummy} )"             # CENTER, Q2=4p4, W=2p74
		    echo "Dummy Run Numbers: [${dummy_center_tmp[@]}]"
		    echo
		    echo "Reading in run numbers for center file ${file_center}..."
		    IFS=', ' read -r -a data_center_tmp <<< "$( grab_runs ${file_center} )"		 # CENTER, Q2=4p4, W=2p74
		    echo "Data Run Numbers: [${data_center_tmp[@]}]"
		    echo
		fi
		LOEPS=0.4805
		HIEPS=0.7148
		KIN="Q4p4W2p74_${EPSILON}e"
	    fi

	    if [[ $Q2 = "3p0" && $W = "3p14" ]]; then
		if [[ $i = "RIGHT" ]]; then
		    file_right_dummy="Q3p0W3p14right_${EPSILON}e_dummy"
		    file_right="Q3p0W3p14right_${EPSILON}e"
		    echo "Reading in run numbers for right file ${file_right_dummy}..."
		    IFS=', ' read -r -a dummy_right_tmp <<< "$( grab_runs ${file_right_dummy} )"             # RIGHT, Q2=3p0, W=3p14
		    echo "Dummy Run Numbers: [${dummy_right_tmp[@]}]"
		    echo
		    echo "Reading in run numbers for right file ${file_right}..."
		    IFS=', ' read -r -a data_right_tmp <<< "$( grab_runs ${file_right} )"		 # RIGHT, Q2=3p0, W=3p14
		    echo "Data Run Numbers: [${data_right_tmp[@]}]"
		    echo
		elif [[ $i = "LEFT" ]]; then
		    file_left_dummy="Q3p0W3p14left_${EPSILON}e_dummy"
		    file_left="Q3p0W3p14left_${EPSILON}e"
		    echo "Reading in run numbers for left file ${file_left_dummy}..."
		    IFS=', ' read -r -a dummy_left_tmp <<< "$( grab_runs ${file_left_dummy} )"             # LEFT, Q2=3p0, W=3p14
		    echo "Dummy Run Numbers: [${dummy_left_tmp[@]}]"
		    echo
		    echo "Reading in run numbers for left file ${file_left}..."
		    IFS=', ' read -r -a data_left_tmp <<< "$( grab_runs ${file_left} )"		 # LEFT, Q2=3p0, W=3p14
		    echo "Data Run Numbers: [${data_left_tmp[@]}]"
		    echo
		elif [[ $i = "CENTER" ]]; then
		    file_center_dummy="Q3p0W3p14center_${EPSILON}e_dummy"
		    file_center="Q3p0W3p14center_${EPSILON}e"
		    echo "Reading in run numbers for center file ${file_center_dummy}..."
		    IFS=', ' read -r -a dummy_center_tmp <<< "$( grab_runs ${file_center_dummy} )"             # CENTER, Q2=3p0, W=3p14
		    echo "Dummy Run Numbers: [${dummy_center_tmp[@]}]"
		    echo
		    echo "Reading in run numbers for center file ${file_center}..."
		    IFS=', ' read -r -a data_center_tmp <<< "$( grab_runs ${file_center} )"		 # CENTER, Q2=3p0, W=3p14
		    echo "Data Run Numbers: [${data_center_tmp[@]}]"
		    echo
		fi
		LOEPS=0.3935
		HIEPS=0.6668
		KIN="Q3p0W3p14_${EPSILON}e"
	    fi

	    if [[ $Q2 = "3p0" && $W = "2p32" ]]; then
		if [[ $i = "RIGHT" ]]; then
		    file_right_dummy="Q3p0W2p32right_${EPSILON}e_dummy"
		    file_right="Q3p0W2p32right_${EPSILON}e"
		    echo "Reading in run numbers for right file ${file_right_dummy}..."
		    IFS=', ' read -r -a dummy_right_tmp <<< "$( grab_runs ${file_right_dummy} )"             # RIGHT, Q2=3p0, W=2p32
		    echo "Dummy Run Numbers: [${dummy_right_tmp[@]}]"
		    echo
		    echo "Reading in run numbers for right file ${file_right}..."
		    IFS=', ' read -r -a data_right_tmp <<< "$( grab_runs ${file_right} )"		 # RIGHT, Q2=3p0, W=2p32
		    echo "Data Run Numbers: [${data_right_tmp[@]}]"
		    echo
		elif [[ $i = "LEFT" ]]; then
		    file_left_dummy="Q3p0W2p32left_${EPSILON}e_dummy"
		    file_left="Q3p0W2p32left_${EPSILON}e"
		    echo "Reading in run numbers for left file ${file_left_dummy}..."
		    IFS=', ' read -r -a dummy_left_tmp <<< "$( grab_runs ${file_left_dummy} )"             # LEFT, Q2=3p0, W=2p32
		    echo "Dummy Run Numbers: [${dummy_left_tmp[@]}]"
		    echo
		    echo "Reading in run numbers for left file ${file_left}..."
		    IFS=', ' read -r -a data_left_tmp <<< "$( grab_runs ${file_left} )"		 # LEFT, Q2=3p0, W=2p32
		    echo "Data Run Numbers: [${data_left_tmp[@]}]"
		    echo
		elif [[ $i = "CENTER" ]]; then
		    file_center_dummy="Q3p0W2p32center_${EPSILON}e_dummy"
		    file_center="Q3p0W2p32center_${EPSILON}e"
		    echo "Reading in run numbers for center file ${file_center_dummy}..."
		    IFS=', ' read -r -a dummy_center_tmp <<< "$( grab_runs ${file_center_dummy} )"             # CENTER, Q2=3p0, W=2p32
		    echo "Dummy Run Numbers: [${dummy_center_tmp[@]}]"
		    echo
		    echo "Reading in run numbers for center file ${file_center}..."
		    IFS=', ' read -r -a data_center_tmp <<< "$( grab_runs ${file_center} )"		 # CENTER, Q2=3p0, W=2p32
		    echo "Data Run Numbers: [${data_center_tmp[@]}]"
		    echo
		fi
		LOEPS=0.5736
		HIEPS=0.8791
		KIN="Q3p0W2p32_${EPSILON}e"
	    fi

	    if [[ $Q2 = "2p1" && $W = "2p95" ]]; then
		if [[ $i = "RIGHT" ]]; then
		    file_right_dummy="Q2p1W2p95right_${EPSILON}e_dummy"
		    file_right="Q2p1W2p95right_${EPSILON}e"
		    echo "Reading in run numbers for right file ${file_right_dummy}..."
		    IFS=', ' read -r -a dummy_right_tmp <<< "$( grab_runs ${file_right_dummy} )"             # RIGHT, Q2=2p1, W=2p95
		    echo "Dummy Run Numbers: [${dummy_right_tmp[@]}]"
		    echo
		    echo "Reading in run numbers for right file ${file_right}..."
		    IFS=', ' read -r -a data_right_tmp <<< "$( grab_runs ${file_right} )"		 # RIGHT, Q2=2p1, W=2p95
		    echo "Data Run Numbers: [${data_right_tmp[@]}]"
		    echo
		elif [[ $i = "LEFT" ]]; then
		    file_left_dummy="Q2p1W2p95left_${EPSILON}e_dummy"
		    file_left="Q2p1W2p95left_${EPSILON}e"
		    echo "Reading in run numbers for left file ${file_left_dummy}..."
		    IFS=', ' read -r -a dummy_left_tmp <<< "$( grab_runs ${file_left_dummy} )"             # LEFT, Q2=2p1, W=2p95
		    echo "Dummy Run Numbers: [${dummy_left_tmp[@]}]"
		    echo
		    echo "Reading in run numbers for left file ${file_left}..."
		    IFS=', ' read -r -a data_left_tmp <<< "$( grab_runs ${file_left} )"		 # LEFT, Q2=2p1, W=2p95
		    echo "Data Run Numbers: [${data_left_tmp[@]}]"
		    echo
		elif [[ $i = "CENTER" ]]; then
		    file_center_dummy="Q2p1W2p95center_${EPSILON}e_dummy"
		    file_center="Q2p1W2p95center_${EPSILON}e"
		    echo "Reading in run numbers for center file ${file_center_dummy}..."
		    IFS=', ' read -r -a dummy_center_tmp <<< "$( grab_runs ${file_center_dummy} )"             # CENTER, Q2=2p1, W=2p95
		    echo "Dummy Run Numbers: [${dummy_center_tmp[@]}]"
		    echo
		    echo "Reading in run numbers for center file ${file_center}..."
		    IFS=', ' read -r -a data_center_tmp <<< "$( grab_runs ${file_center} )"		 # CENTER, Q2=2p1, W=2p95
		    echo "Data Run Numbers: [${data_center_tmp[@]}]"
		    echo
		fi
		LOEPS=0.2477
		HIEPS=0.7864
		KIN="Q2p1W2p95_${EPSILON}e"
	    fi

	    if [[ $Q2 = "0p5" && $W = "2p40" ]]; then
		if [[ $i = "RIGHT" ]]; then
		    file_right_dummy="Q0p5W2p40right_${EPSILON}e_dummy"
		    file_right="Q0p5W2p40right_${EPSILON}e"
		    echo "Reading in run numbers for right file ${file_right_dummy}..."
		    IFS=', ' read -r -a dummy_right_tmp <<< "$( grab_runs ${file_right_dummy} )"             # RIGHT, Q2=0p5, W=2p40
		    echo "Dummy Run Numbers: [${dummy_right_tmp[@]}]"
		    echo
		    echo "Reading in run numbers for right file ${file_right}..."
		    IFS=', ' read -r -a data_right_tmp <<< "$( grab_runs ${file_right} )"		 # RIGHT, Q2=0p5, W=2p40
		    echo "Data Run Numbers: [${data_right_tmp[@]}]"
		    echo
		elif [[ $i = "LEFT" ]]; then
		    file_left_dummy="Q0p5W2p40left_${EPSILON}e_dummy"
		    file_left="Q0p5W2p40left_${EPSILON}e"
		    echo "Reading in run numbers for left file ${file_left_dummy}..."
		    IFS=', ' read -r -a dummy_left_tmp <<< "$( grab_runs ${file_left_dummy} )"             # LEFT, Q2=0p5, W=2p40
		    echo "Dummy Run Numbers: [${dummy_left_tmp[@]}]"
		    echo
		    echo "Reading in run numbers for left file ${file_left}..."
		    IFS=', ' read -r -a data_left_tmp <<< "$( grab_runs ${file_left} )"		 # LEFT, Q2=0p5, W=2p40
		    echo "Data Run Numbers: [${data_left_tmp[@]}]"
		    echo
		elif [[ $i = "CENTER" ]]; then
		    file_center_dummy="Q0p5W2p40center_${EPSILON}e_dummy"
		    file_center="Q0p5W2p40center_${EPSILON}e"
		    echo "Reading in run numbers for center file ${file_center_dummy}..."
		    IFS=', ' read -r -a dummy_center_tmp <<< "$( grab_runs ${file_center_dummy} )"             # CENTER, Q2=0p5, W=2p40
		    echo "Dummy Run Numbers: [${dummy_center_tmp[@]}]"
		    echo
		    echo "Reading in run numbers for center file ${file_center}..."
		    IFS=', ' read -r -a data_center_tmp <<< "$( grab_runs ${file_center} )"		 # CENTER, Q2=0p5, W=2p40
		    echo "Data Run Numbers: [${data_center_tmp[@]}]"
		    echo
		fi
		LOEPS=0.4515
		HIEPS=0.6979
		KIN="Q0p5W2p40_${EPSILON}e"
	    fi

	    if [[ $Q2 = "0p4" && $W = "2p20" ]]; then
		if [[ $i = "RIGHT" ]]; then
		    file_right_dummy="Q0p4W2p20right_${EPSILON}e_dummy"
		    file_right="Q0p4W2p20right_${EPSILON}e"
		    echo "Reading in run numbers for right file ${file_right_dummy}..."
		    IFS=', ' read -r -a dummy_right_tmp <<< "$( grab_runs ${file_right_dummy} )"             # RIGHT, Q2=0p4, W=2p20
		    echo "Dummy Run Numbers: [${dummy_right_tmp[@]}]"
		    echo
		    echo "Reading in run numbers for right file ${file_right}..."
		    IFS=', ' read -r -a data_right_tmp <<< "$( grab_runs ${file_right} )"		 # RIGHT, Q2=0p4, W=2p20
		    echo "Data Run Numbers: [${data_right_tmp[@]}]"
		    echo
		elif [[ $i = "LEFT" ]]; then
		    file_left_dummy="Q0p4W2p20left_${EPSILON}e_dummy"
		    file_left="Q0p4W2p20left_${EPSILON}e"
		    echo "Reading in run numbers for left file ${file_left_dummy}..."
		    IFS=', ' read -r -a dummy_left_tmp <<< "$( grab_runs ${file_left_dummy} )"             # LEFT, Q2=0p4, W=2p20
		    echo "Dummy Run Numbers: [${dummy_left_tmp[@]}]"
		    echo
		    echo "Reading in run numbers for left file ${file_left}..."
		    IFS=', ' read -r -a data_left_tmp <<< "$( grab_runs ${file_left} )"		 # LEFT, Q2=0p4, W=2p20
		    echo "Data Run Numbers: [${data_left_tmp[@]}]"
		    echo
		elif [[ $i = "CENTER" ]]; then
		    file_center_dummy="Q0p4W2p20center_${EPSILON}e_dummy"
		    file_center="Q0p4W2p20center_${EPSILON}e"
		    echo "Reading in run numbers for center file ${file_center_dummy}..."
		    IFS=', ' read -r -a dummy_center_tmp <<< "$( grab_runs ${file_center_dummy} )"             # CENTER, Q2=0p4, W=2p20
		    echo "Dummy Run Numbers: [${dummy_center_tmp[@]}]"
		    echo
		    echo "Reading in run numbers for center file ${file_center}..."
		    IFS=', ' read -r -a data_center_tmp <<< "$( grab_runs ${file_center} )"		 # CENTER, Q2=0p4, W=2p20
		    echo "Data Run Numbers: [${data_center_tmp[@]}]"
		    echo
		fi
		LOEPS=0.2860
		HIEPS=0.7810
		KIN="Q0p4W2p20_${EPSILON}e"
	    fi
	    
	    ##############
	    ##############
	    ##############
	done

	# Define input and output file names
	OutDATAFilename="Analysed_Data_${KIN}"
	OutDUMMYFilename="Analysed_Dummy_${KIN}"
	OutFullAnalysisFilename="FullAnalysis_${KIN}"
	
	if [[ $ParticleType = "kaon" ]]; then
	    TreeNames="Uncut_Kaon_Events Cut_Kaon_Events_all_noRF Cut_Kaon_Events_prompt_noRF Cut_Kaon_Events_rand_noRF Cut_Kaon_Events_all_RF Cut_Kaon_Events_prompt_RF Cut_Kaon_Events_rand_RF"
	fi
	if [[ $ParticleType = "pion" ]]; then
	    TreeNames="Uncut_Pion_Events Cut_Pion_Events_all_noRF Cut_Pion_Events_prompt_noRF Cut_Pion_Events_rand_noRF Cut_Pion_Events_all_RF Cut_Pion_Events_prompt_RF Cut_Pion_Events_rand_RF"
	fi
	if [[ $ParticleType = "proton" ]]; then
	    TreeNames="Uncut_Proton_Events Cut_Proton_Events_all_noRF Cut_Proton_Events_prompt_noRF Cut_Proton_Events_rand_noRF Cut_Proton_Events_all_RF Cut_Proton_Events_prompt_RF Cut_Proton_Events_rand_RF"
	fi

	# Checks that array isn't empty
	if [ ${#dummy_right_tmp[@]} -ne 0 ]; then
	    if [ -f "${OUTPATH}/Right_${ParticleType}_${OutDUMMYFilename}.root" ]; then
		echo
		echo "${OUTPATH}/Right_${ParticleType}_${OutDUMMYFilename}.root exists already, deleting..."
		rm -f "${OUTPATH}/Right_${ParticleType}_${OutDUMMYFilename}.root"
	    fi
	    echo
	    echo "Combining right ${ParticleType} dummy..."
	    echo
	    cd "${LTANAPATH}/src/setup"
	    merge_production_inputs "${SKIM_OUTPUT_DIR}/" "${OUTPATH}/" "_-1_Raw_Data" "${TreeNames}" "Right_${ParticleType}_${OutDUMMYFilename}" "${dummy_right_tmp[*]}" "${ParticleType}" "${LTANAPATH}/log/Right_${ParticleType}_${OutDUMMYFilename}.err" || { if [[ "${LT_ANALYSIS_ESTIMATOR:-legacy}" == "joint_d" ]]; then exit 1; fi; }
	    echo
	    if [ -f "${OUTPATH}/Right_${ParticleType}_${OutDUMMYFilename}.root" ]; then
		for i in "${dummy_right_tmp[@]}"
		do       
		    if [ -f "${SKIM_OUTPUT_DIR}/${ParticleType}_${i}_-1_Raw_Data.root" ]; then
			cd "${SKIM_OUTPUT_DIR}"
		    else
			echo "WARNING: ${ParticleType}_${i}_Raw_Data.root does not exist!" >> "${LTANAPATH}/log/Right_${ParticleType}_${OutDUMMYFilename}.err"
			echo "WARNING: ${ParticleType}_${i}_Raw_Data.root does not exist!" >&2 # Redirect to stderr
		    fi
		done	 
	    fi
	    echo
	fi

	# Checks that array isn't empty
	if [ ${#data_right_tmp[@]} -ne 0 ]; then
	    if [ -f "${OUTPATH}/Right_${ParticleType}_${OutDATAFilename}.root" ]; then
		echo
		echo "${OUTPATH}/Right_${ParticleType}_${OutDATAFilename}.root exists already, deleting..."
		rm -f "${OUTPATH}/Right_${ParticleType}_${OutDATAFilename}.root"
	    fi
	    echo
	    echo "Combining right ${ParticleType} data..."
	    echo
	    cd "${LTANAPATH}/src/setup"
	    merge_production_inputs "${SKIM_OUTPUT_DIR}/" "${OUTPATH}/" "_-1_Raw_Data" "${TreeNames}" "Right_${ParticleType}_${OutDATAFilename}" "${data_right_tmp[*]}" "${ParticleType}" "${LTANAPATH}/log/Right_${ParticleType}_${OutDATAFilename}.err" || { if [[ "${LT_ANALYSIS_ESTIMATOR:-legacy}" == "joint_d" ]]; then exit 1; fi; }
	    echo
	    if [ -f "${OUTPATH}/Right_${ParticleType}_${OutDATAFilename}.root" ]; then
		for i in "${data_right_tmp[@]}"
		do       
		    if [ -f "${SKIM_OUTPUT_DIR}/${ParticleType}_${i}_-1_Raw_Data.root" ]; then
			cd "${SKIM_OUTPUT_DIR}"
		    else
			echo "WARNING: ${ParticleType}_${i}_Raw_Data.root does not exist!" >> "${LTANAPATH}/log/Right_${ParticleType}_${OutDATAFilename}.err"
			echo "WARNING: ${ParticleType}_${i}_Raw_Data.root does not exist!" >&2 # Redirect to stderr
		    fi
		done	 
	    fi
	    echo
	fi

	# Checks that array isn't empty
	if [ ${#dummy_left_tmp[@]} -ne 0 ]; then
	    if [ -f "${OUTPATH}/Left_${ParticleType}_${OutDUMMYFilename}.root" ]; then
		echo
		echo "${OUTPATH}/Left_${ParticleType}_${OutDUMMYFilename}.root exists already, deleting..."
		rm -f "${OUTPATH}/Left_${ParticleType}_${OutDUMMYFilename}.root"
	    fi
	    echo
	    echo "Combining left ${ParticleType} dummy..."
	    echo
	    cd "${LTANAPATH}/src/setup"
	    merge_production_inputs "${SKIM_OUTPUT_DIR}/" "${OUTPATH}/" "_-1_Raw_Data" "${TreeNames}" "Left_${ParticleType}_${OutDUMMYFilename}" "${dummy_left_tmp[*]}" "${ParticleType}" "${LTANAPATH}/log/Left_${ParticleType}_${OutDUMMYFilename}.err" || { if [[ "${LT_ANALYSIS_ESTIMATOR:-legacy}" == "joint_d" ]]; then exit 1; fi; }
	    echo
	    if [ -f "${OUTPATH}/Left_${ParticleType}_${OutDUMMYFilename}.root" ]; then
		for i in "${dummy_left_tmp[@]}"
		do       
		    if [ -f "${SKIM_OUTPUT_DIR}/${ParticleType}_${i}_-1_Raw_Data.root" ]; then
			cd "${SKIM_OUTPUT_DIR}"
		    else
			echo "WARNING: ${ParticleType}_${i}_Raw_Data.root does not exist!" >> "${LTANAPATH}/log/Left_${ParticleType}_${OutDUMMYFilename}.err"
			echo "WARNING: ${ParticleType}_${i}_Raw_Data.root does not exist!" >&2 # Redirect to stderr
		    fi
		done	 
	    fi
	    echo
	fi

	# Checks that array isn't empty
	if [ ${#data_left_tmp[@]} -ne 0 ]; then
	    if [ -f "${OUTPATH}/Left_${ParticleType}_${OutDATAFilename}.root" ]; then
		echo
		echo "${OUTPATH}/Left_${ParticleType}_${OutDATAFilename}.root exists already, deleting..."
		rm -f "${OUTPATH}/Left_${ParticleType}_${OutDATAFilename}.root"
	    fi
	    echo
	    echo "Combining left ${ParticleType} data..."
	    echo
	    cd "${LTANAPATH}/src/setup"
	    merge_production_inputs "${SKIM_OUTPUT_DIR}/" "${OUTPATH}/" "_-1_Raw_Data" "${TreeNames}" "Left_${ParticleType}_${OutDATAFilename}" "${data_left_tmp[*]}" "${ParticleType}" "${LTANAPATH}/log/Left_${ParticleType}_${OutDATAFilename}.err" || { if [[ "${LT_ANALYSIS_ESTIMATOR:-legacy}" == "joint_d" ]]; then exit 1; fi; }
	    echo
	    if [ -f "${OUTPATH}/Left_${ParticleType}_${OutDATAFilename}.root" ]; then
		for i in "${data_left_tmp[@]}"
		do       
		    if [ -f "${SKIM_OUTPUT_DIR}/${ParticleType}_${i}_-1_Raw_Data.root" ]; then
			cd "${SKIM_OUTPUT_DIR}"
		    else
			echo "WARNING: ${ParticleType}_${i}_Raw_Data.root does not exist!" >> "${LTANAPATH}/log/Left_${ParticleType}_${OutDATAFilename}.err"
			echo "WARNING: ${ParticleType}_${i}_Raw_Data.root does not exist!" >&2 # Redirect to stderr
		    fi
		done	 
	    fi
	    echo
	fi

	# Checks that array isn't empty
	if [ ${#dummy_center_tmp[@]} -ne 0 ]; then
	    if [ -f "${OUTPATH}/Center_${ParticleType}_${OutDUMMYFilename}.root" ]; then
		echo
		echo "${OUTPATH}/Center_${ParticleType}_${OutDUMMYFilename}.root exists already, deleting..."
		rm -f "${OUTPATH}/Center_${ParticleType}_${OutDUMMYFilename}.root"
	    fi
	    echo
	    echo "Combining center ${ParticleType} dummy..."
	    echo
	    cd "${LTANAPATH}/src/setup"
	    merge_production_inputs "${SKIM_OUTPUT_DIR}/" "${OUTPATH}/" "_-1_Raw_Data" "${TreeNames}" "Center_${ParticleType}_${OutDUMMYFilename}" "${dummy_center_tmp[*]}" "${ParticleType}" "${LTANAPATH}/log/Center_${ParticleType}_${OutDUMMYFilename}.err" || { if [[ "${LT_ANALYSIS_ESTIMATOR:-legacy}" == "joint_d" ]]; then exit 1; fi; }
	    echo
	    if [ -f "${OUTPATH}/Center_${ParticleType}_${OutDUMMYFilename}.root" ]; then
		for i in "${dummy_center_tmp[@]}"
		do       
		    if [ -f "${SKIM_OUTPUT_DIR}/${ParticleType}_${i}_-1_Raw_Data.root" ]; then
			cd "${SKIM_OUTPUT_DIR}"
		    else
			echo "WARNING: ${ParticleType}_${i}_Raw_Data.root does not exist!" >> "${LTANAPATH}/log/Center_${ParticleType}_${OutDUMMYFilename}.err"
			echo "WARNING: ${ParticleType}_${i}_Raw_Data.root does not exist!" >&2 # Redirect to stderr
		    fi
		done	 
	    fi
	    echo
	fi

	# Checks that array isn't empty
	if [ ${#data_center_tmp[@]} -ne 0 ]; then
	    if [ -f "${OUTPATH}/Center_${ParticleType}_${OutDATAFilename}.root" ]; then
		echo
		echo "${OUTPATH}/Center_${ParticleType}_${OutDATAFilename}.root exists already, deleting..."
		rm -f "${OUTPATH}/Center_${ParticleType}_${OutDATAFilename}.root"
	    fi
	    echo
	    echo "Combining center ${ParticleType} data..."
	    echo
	    cd "${LTANAPATH}/src/setup"
	    merge_production_inputs "${SKIM_OUTPUT_DIR}/" "${OUTPATH}/" "_-1_Raw_Data" "${TreeNames}" "Center_${ParticleType}_${OutDATAFilename}" "${data_center_tmp[*]}" "${ParticleType}" "${LTANAPATH}/log/Center_${ParticleType}_${OutDATAFilename}.err" || { if [[ "${LT_ANALYSIS_ESTIMATOR:-legacy}" == "joint_d" ]]; then exit 1; fi; }
	    echo
	    if [ -f "${OUTPATH}/Center_${ParticleType}_${OutDATAFilename}.root" ]; then
		for i in "${data_center_tmp[@]}"
		do       
		    if [ -f "${SKIM_OUTPUT_DIR}/${ParticleType}_${i}_-1_Raw_Data.root" ]; then
			cd "${SKIM_OUTPUT_DIR}"
		    else
			echo "WARNING: ${ParticleType}_${i}_Raw_Data.root does not exist!" >> "${LTANAPATH}/log/Center_${ParticleType}_${OutDATAFilename}.err"
			echo "WARNING: ${ParticleType}_${i}_Raw_Data.root does not exist!" >&2 # Redirect to stderr
		    fi
		done	 
	    fi
	    echo
	fi
    fi
done

# `main.py`, `main_iter.py`, and `main_auto.py` resolve all binning/range
# fields from the authoritative central config after receiving this sentinel.

# Define global variables for lt_analysis scripts
POL="+1" # All KaonLT is positive polarity

##############
##############
##############

if [[ $i_flag != "true" && $a_flag != "true" ]]; then
    # Need to rerun loop separately so that the combined files for high and low epsilon exists for diamond cut script
    declare -a EPS=("low" "high")
    for j in "${EPS[@]}"
    do

	# Redefine epsilon based on loop
	EPSILON=$j

	# Function that calls python script to grab run numbers
	grab_runs () {
	    RunList=$1
	    # Location of list of run lists
	    INPDIR="${UTILPATH}/run_list/${ANATYPE}LT/${RunList}"
	    if [[ -e $INPDIR ]]; then
		cd "${LTANAPATH}/src/setup"
		RunNumArr=$(python3 getRunNumbers.py $INPDIR)
		echo $RunNumArr
	    else
		exit
	    fi
	}

	echo
	echo "---------------------------------------------------------"
	echo
	echo "${formatted_date}"
	echo
	echo "Beginning analysis for Q2=${Q2}, W=${W}, ${EPSILON} setting..."
	echo
	echo "                       Binning/ranges: resolved by background_config.py"
	echo
	echo "---------------------------------------------------------"
	echo

	data_right_tmp=()
	data_left_tmp=()
	data_center_tmp=()
	dummy_right_tmp=()
	dummy_left_tmp=()
	dummy_center_tmp=()
	# Get run numbers for left, right, and, center settings
	declare -a PHI=("RIGHT" "LEFT" "CENTER")
	for i in "${PHI[@]}"
	do
	    ##############
	    # HARD CODED #
	    ##############	    
	    if [[ $Q2 = "5p5" && $W = "3p02" ]]; then
		if [[ $i = "RIGHT" ]]; then
		    # Define run list based off kinematics selected
		    file_right_dummy="Q5p5W3p02right_${EPSILON}e_dummy"
		    file_right="Q5p5W3p02right_${EPSILON}e"
		    echo "Reading in run numbers for right file ${file_right_dummy}..."
		    # Converts python output to bash array
		    IFS=', ' read -r -a dummy_right_tmp <<< "$( grab_runs ${file_right_dummy} )"             # RIGHT, Q2=5p5, W=3p02
		    echo "Dummy Run Numbers: [${dummy_right_tmp[@]}]"
		    echo
		    echo "Reading in run numbers for right file ${file_right}..."
		    IFS=', ' read -r -a data_right_tmp <<< "$( grab_runs ${file_right} )"             # RIGHT, Q2=5p5, W=3p02
		    echo "Data Run Numbers: [${data_right_tmp[@]}]"
		    echo
		elif [[ $i = "LEFT" ]]; then
		    file_left_dummy="Q5p5W3p02left_${EPSILON}e_dummy"
		    file_left="Q5p5W3p02left_${EPSILON}e"
		    echo "Reading in run numbers for left file ${file_left_dummy}..."
		    IFS=', ' read -r -a dummy_left_tmp <<< "$( grab_runs ${file_left_dummy} )"             # LEFT, Q2=5p5, W=3p02
		    echo "Dummy Run Numbers: [${dummy_left_tmp[@]}]"
		    echo
		    echo "Reading in run numbers for left file ${file_left}..."
		    IFS=', ' read -r -a data_left_tmp <<< "$( grab_runs ${file_left} )"		 # LEFT, Q2=5p5, W=3p02
		    echo "Data Run Numbers: [${data_left_tmp[@]}]"
		    echo
		elif [[ $i = "CENTER" ]]; then
		    file_center_dummy="Q5p5W3p02center_${EPSILON}e_dummy"
		    file_center="Q5p5W3p02center_${EPSILON}e"
		    echo "Reading in run numbers for center file ${file_center_dummy}..."
		    IFS=', ' read -r -a dummy_center_tmp <<< "$( grab_runs ${file_center_dummy} )"             # CENTER, Q2=5p5, W=3p02
		    echo "Dummy Run Numbers: [${dummy_center_tmp[@]}]"
		    echo
		    echo "Reading in run numbers for center file ${file_center}..."
		    IFS=', ' read -r -a data_center_tmp <<< "$( grab_runs ${file_center} )"		 # CENTER, Q2=5p5, W=3p02
		    echo "Data Run Numbers: [${data_center_tmp[@]}]"
		    echo
		fi
		LOEPS=0.1838
		HIEPS=0.5291
		KIN="Q5p5W3p02_${EPSILON}e"
	    fi

	    if [[ $Q2 = "4p4" && $W = "2p74" ]]; then
		if [[ $i = "RIGHT" ]]; then
		    file_right_dummy="Q4p4W2p74right_${EPSILON}e_dummy"
		    file_right="Q4p4W2p74right_${EPSILON}e"
		    echo "Reading in run numbers for right file ${file_right_dummy}..."
		    IFS=', ' read -r -a dummy_right_tmp <<< "$( grab_runs ${file_right_dummy} )"             # RIGHT, Q2=4p4, W=2p74
		    echo "Dummy Run Numbers: [${dummy_right_tmp[@]}]"
		    echo
		    echo "Reading in run numbers for right file ${file_right}..."
		    IFS=', ' read -r -a data_right_tmp <<< "$( grab_runs ${file_right} )"		 # RIGHT, Q2=4p4, W=2p74
		    echo "Data Run Numbers: [${data_right_tmp[@]}]"
		    echo
		elif [[ $i = "LEFT" ]]; then
		    file_left_dummy="Q4p4W2p74left_${EPSILON}e_dummy"
		    file_left="Q4p4W2p74left_${EPSILON}e"
		    echo "Reading in run numbers for left file ${file_left_dummy}..."
		    IFS=', ' read -r -a dummy_left_tmp <<< "$( grab_runs ${file_left_dummy} )"             # LEFT, Q2=4p4, W=2p74
		    echo "Dummy Run Numbers: [${dummy_left_tmp[@]}]"
		    echo
		    echo "Reading in run numbers for left file ${file_left}..."
		    IFS=', ' read -r -a data_left_tmp <<< "$( grab_runs ${file_left} )"		 # LEFT, Q2=4p4, W=2p74
		    echo "Data Run Numbers: [${data_left_tmp[@]}]"
		    echo
		elif [[ $i = "CENTER" ]]; then
		    file_center_dummy="Q4p4W2p74center_${EPSILON}e_dummy"
		    file_center="Q4p4W2p74center_${EPSILON}e"
		    echo "Reading in run numbers for center file ${file_center_dummy}..."
		    IFS=', ' read -r -a dummy_center_tmp <<< "$( grab_runs ${file_center_dummy} )"             # CENTER, Q2=4p4, W=2p74
		    echo "Dummy Run Numbers: [${dummy_center_tmp[@]}]"
		    echo
		    echo "Reading in run numbers for center file ${file_center}..."
		    IFS=', ' read -r -a data_center_tmp <<< "$( grab_runs ${file_center} )"		 # CENTER, Q2=4p4, W=2p74
		    echo "Data Run Numbers: [${data_center_tmp[@]}]"
		    echo
		fi
		LOEPS=0.4805
		HIEPS=0.7148
		KIN="Q4p4W2p74_${EPSILON}e"
	    fi

	    if [[ $Q2 = "3p0" && $W = "3p14" ]]; then
		if [[ $i = "RIGHT" ]]; then
		    file_right_dummy="Q3p0W3p14right_${EPSILON}e_dummy"
		    file_right="Q3p0W3p14right_${EPSILON}e"
		    echo "Reading in run numbers for right file ${file_right_dummy}..."
		    IFS=', ' read -r -a dummy_right_tmp <<< "$( grab_runs ${file_right_dummy} )"             # RIGHT, Q2=3p0, W=3p14
		    echo "Dummy Run Numbers: [${dummy_right_tmp[@]}]"
		    echo
		    echo "Reading in run numbers for right file ${file_right}..."
		    IFS=', ' read -r -a data_right_tmp <<< "$( grab_runs ${file_right} )"		 # RIGHT, Q2=3p0, W=3p14
		    echo "Data Run Numbers: [${data_right_tmp[@]}]"
		    echo
		elif [[ $i = "LEFT" ]]; then
		    file_left_dummy="Q3p0W3p14left_${EPSILON}e_dummy"
		    file_left="Q3p0W3p14left_${EPSILON}e"
		    echo "Reading in run numbers for left file ${file_left_dummy}..."
		    IFS=', ' read -r -a dummy_left_tmp <<< "$( grab_runs ${file_left_dummy} )"             # LEFT, Q2=3p0, W=3p14
		    echo "Dummy Run Numbers: [${dummy_left_tmp[@]}]"
		    echo
		    echo "Reading in run numbers for left file ${file_left}..."
		    IFS=', ' read -r -a data_left_tmp <<< "$( grab_runs ${file_left} )"		 # LEFT, Q2=3p0, W=3p14
		    echo "Data Run Numbers: [${data_left_tmp[@]}]"
		    echo
		elif [[ $i = "CENTER" ]]; then
		    file_center_dummy="Q3p0W3p14center_${EPSILON}e_dummy"
		    file_center="Q3p0W3p14center_${EPSILON}e"
		    echo "Reading in run numbers for center file ${file_center_dummy}..."
		    IFS=', ' read -r -a dummy_center_tmp <<< "$( grab_runs ${file_center_dummy} )"             # CENTER, Q2=3p0, W=3p14
		    echo "Dummy Run Numbers: [${dummy_center_tmp[@]}]"
		    echo
		    echo "Reading in run numbers for center file ${file_center}..."
		    IFS=', ' read -r -a data_center_tmp <<< "$( grab_runs ${file_center} )"		 # CENTER, Q2=3p0, W=3p14
		    echo "Data Run Numbers: [${data_center_tmp[@]}]"
		    echo
		fi
		LOEPS=0.3935
		HIEPS=0.6668
		KIN="Q3p0W3p14_${EPSILON}e"
	    fi

	    if [[ $Q2 = "3p0" && $W = "2p32" ]]; then
		if [[ $i = "RIGHT" ]]; then
		    file_right_dummy="Q3p0W2p32right_${EPSILON}e_dummy"
		    file_right="Q3p0W2p32right_${EPSILON}e"
		    echo "Reading in run numbers for right file ${file_right_dummy}..."
		    IFS=', ' read -r -a dummy_right_tmp <<< "$( grab_runs ${file_right_dummy} )"             # RIGHT, Q2=3p0, W=2p32
		    echo "Dummy Run Numbers: [${dummy_right_tmp[@]}]"
		    echo
		    echo "Reading in run numbers for right file ${file_right}..."
		    IFS=', ' read -r -a data_right_tmp <<< "$( grab_runs ${file_right} )"		 # RIGHT, Q2=3p0, W=2p32
		    echo "Data Run Numbers: [${data_right_tmp[@]}]"
		    echo
		elif [[ $i = "LEFT" ]]; then
		    file_left_dummy="Q3p0W2p32left_${EPSILON}e_dummy"
		    file_left="Q3p0W2p32left_${EPSILON}e"
		    echo "Reading in run numbers for left file ${file_left_dummy}..."
		    IFS=', ' read -r -a dummy_left_tmp <<< "$( grab_runs ${file_left_dummy} )"             # LEFT, Q2=3p0, W=2p32
		    echo "Dummy Run Numbers: [${dummy_left_tmp[@]}]"
		    echo
		    echo "Reading in run numbers for left file ${file_left}..."
		    IFS=', ' read -r -a data_left_tmp <<< "$( grab_runs ${file_left} )"		 # LEFT, Q2=3p0, W=2p32
		    echo "Data Run Numbers: [${data_left_tmp[@]}]"
		    echo
		elif [[ $i = "CENTER" ]]; then
		    file_center_dummy="Q3p0W2p32center_${EPSILON}e_dummy"
		    file_center="Q3p0W2p32center_${EPSILON}e"
		    echo "Reading in run numbers for center file ${file_center_dummy}..."
		    IFS=', ' read -r -a dummy_center_tmp <<< "$( grab_runs ${file_center_dummy} )"             # CENTER, Q2=3p0, W=2p32
		    echo "Dummy Run Numbers: [${dummy_center_tmp[@]}]"
		    echo
		    echo "Reading in run numbers for center file ${file_center}..."
		    IFS=', ' read -r -a data_center_tmp <<< "$( grab_runs ${file_center} )"		 # CENTER, Q2=3p0, W=2p32
		    echo "Data Run Numbers: [${data_center_tmp[@]}]"
		    echo
		fi
		LOEPS=0.5736
		HIEPS=0.8791
		KIN="Q3p0W2p32_${EPSILON}e"
	    fi

	    if [[ $Q2 = "2p1" && $W = "2p95" ]]; then
		if [[ $i = "RIGHT" ]]; then
		    file_right_dummy="Q2p1W2p95right_${EPSILON}e_dummy"
		    file_right="Q2p1W2p95right_${EPSILON}e"
		    echo "Reading in run numbers for right file ${file_right_dummy}..."
		    IFS=', ' read -r -a dummy_right_tmp <<< "$( grab_runs ${file_right_dummy} )"             # RIGHT, Q2=2p1, W=2p95
		    echo "Dummy Run Numbers: [${dummy_right_tmp[@]}]"
		    echo
		    echo "Reading in run numbers for right file ${file_right}..."
		    IFS=', ' read -r -a data_right_tmp <<< "$( grab_runs ${file_right} )"		 # RIGHT, Q2=2p1, W=2p95
		    echo "Data Run Numbers: [${data_right_tmp[@]}]"
		    echo
		elif [[ $i = "LEFT" ]]; then
		    file_left_dummy="Q2p1W2p95left_${EPSILON}e_dummy"
		    file_left="Q2p1W2p95left_${EPSILON}e"
		    echo "Reading in run numbers for left file ${file_left_dummy}..."
		    IFS=', ' read -r -a dummy_left_tmp <<< "$( grab_runs ${file_left_dummy} )"             # LEFT, Q2=2p1, W=2p95
		    echo "Dummy Run Numbers: [${dummy_left_tmp[@]}]"
		    echo
		    echo "Reading in run numbers for left file ${file_left}..."
		    IFS=', ' read -r -a data_left_tmp <<< "$( grab_runs ${file_left} )"		 # LEFT, Q2=2p1, W=2p95
		    echo "Data Run Numbers: [${data_left_tmp[@]}]"
		    echo
		elif [[ $i = "CENTER" ]]; then
		    file_center_dummy="Q2p1W2p95center_${EPSILON}e_dummy"
		    file_center="Q2p1W2p95center_${EPSILON}e"
		    echo "Reading in run numbers for center file ${file_center_dummy}..."
		    IFS=', ' read -r -a dummy_center_tmp <<< "$( grab_runs ${file_center_dummy} )"             # CENTER, Q2=2p1, W=2p95
		    echo "Dummy Run Numbers: [${dummy_center_tmp[@]}]"
		    echo
		    echo "Reading in run numbers for center file ${file_center}..."
		    IFS=', ' read -r -a data_center_tmp <<< "$( grab_runs ${file_center} )"		 # CENTER, Q2=2p1, W=2p95
		    echo "Data Run Numbers: [${data_center_tmp[@]}]"
		    echo
		fi
		LOEPS=0.2477
		HIEPS=0.7864
		KIN="Q2p1W2p95_${EPSILON}e"
	    fi

	    if [[ $Q2 = "0p5" && $W = "2p40" ]]; then
		if [[ $i = "RIGHT" ]]; then
		    file_right_dummy="Q0p5W2p40right_${EPSILON}e_dummy"
		    file_right="Q0p5W2p40right_${EPSILON}e"
		    echo "Reading in run numbers for right file ${file_right_dummy}..."
		    IFS=', ' read -r -a dummy_right_tmp <<< "$( grab_runs ${file_right_dummy} )"             # RIGHT, Q2=0p5, W=2p40
		    echo "Dummy Run Numbers: [${dummy_right_tmp[@]}]"
		    echo
		    echo "Reading in run numbers for right file ${file_right}..."
		    IFS=', ' read -r -a data_right_tmp <<< "$( grab_runs ${file_right} )"		 # RIGHT, Q2=0p5, W=2p40
		    echo "Data Run Numbers: [${data_right_tmp[@]}]"
		    echo
		elif [[ $i = "LEFT" ]]; then
		    file_left_dummy="Q0p5W2p40left_${EPSILON}e_dummy"
		    file_left="Q0p5W2p40left_${EPSILON}e"
		    echo "Reading in run numbers for left file ${file_left_dummy}..."
		    IFS=', ' read -r -a dummy_left_tmp <<< "$( grab_runs ${file_left_dummy} )"             # LEFT, Q2=0p5, W=2p40
		    echo "Dummy Run Numbers: [${dummy_left_tmp[@]}]"
		    echo
		    echo "Reading in run numbers for left file ${file_left}..."
		    IFS=', ' read -r -a data_left_tmp <<< "$( grab_runs ${file_left} )"		 # LEFT, Q2=0p5, W=2p40
		    echo "Data Run Numbers: [${data_left_tmp[@]}]"
		    echo
		elif [[ $i = "CENTER" ]]; then
		    file_center_dummy="Q0p5W2p40center_${EPSILON}e_dummy"
		    file_center="Q0p5W2p40center_${EPSILON}e"
		    echo "Reading in run numbers for center file ${file_center_dummy}..."
		    IFS=', ' read -r -a dummy_center_tmp <<< "$( grab_runs ${file_center_dummy} )"             # CENTER, Q2=0p5, W=2p40
		    echo "Dummy Run Numbers: [${dummy_center_tmp[@]}]"
		    echo
		    echo "Reading in run numbers for center file ${file_center}..."
		    IFS=', ' read -r -a data_center_tmp <<< "$( grab_runs ${file_center} )"		 # CENTER, Q2=0p5, W=2p40
		    echo "Data Run Numbers: [${data_center_tmp[@]}]"
		    echo
		fi
		LOEPS=0.4515
		HIEPS=0.6979
		KIN="Q0p5W2p40_${EPSILON}e"
	    fi

	    if [[ $Q2 = "0p4" && $W = "2p20" ]]; then
		if [[ $i = "RIGHT" ]]; then
		    file_right_dummy="Q0p4W2p20right_${EPSILON}e_dummy"
		    file_right="Q0p4W2p20right_${EPSILON}e"
		    echo "Reading in run numbers for right file ${file_right_dummy}..."
		    IFS=', ' read -r -a dummy_right_tmp <<< "$( grab_runs ${file_right_dummy} )"             # RIGHT, Q2=0p4, W=2p20
		    echo "Dummy Run Numbers: [${dummy_right_tmp[@]}]"
		    echo
		    echo "Reading in run numbers for right file ${file_right}..."
		    IFS=', ' read -r -a data_right_tmp <<< "$( grab_runs ${file_right} )"		 # RIGHT, Q2=0p4, W=2p20
		    echo "Data Run Numbers: [${data_right_tmp[@]}]"
		    echo
		elif [[ $i = "LEFT" ]]; then
		    file_left_dummy="Q0p4W2p20left_${EPSILON}e_dummy"
		    file_left="Q0p4W2p20left_${EPSILON}e"
		    echo "Reading in run numbers for left file ${file_left_dummy}..."
		    IFS=', ' read -r -a dummy_left_tmp <<< "$( grab_runs ${file_left_dummy} )"             # LEFT, Q2=0p4, W=2p20
		    echo "Dummy Run Numbers: [${dummy_left_tmp[@]}]"
		    echo
		    echo "Reading in run numbers for left file ${file_left}..."
		    IFS=', ' read -r -a data_left_tmp <<< "$( grab_runs ${file_left} )"		 # LEFT, Q2=0p4, W=2p20
		    echo "Data Run Numbers: [${data_left_tmp[@]}]"
		    echo
		elif [[ $i = "CENTER" ]]; then
		    file_center_dummy="Q0p4W2p20center_${EPSILON}e_dummy"
		    file_center="Q0p4W2p20center_${EPSILON}e"
		    echo "Reading in run numbers for center file ${file_center_dummy}..."
		    IFS=', ' read -r -a dummy_center_tmp <<< "$( grab_runs ${file_center_dummy} )"             # CENTER, Q2=0p4, W=2p20
		    echo "Dummy Run Numbers: [${dummy_center_tmp[@]}]"
		    echo
		    echo "Reading in run numbers for center file ${file_center}..."
		    IFS=', ' read -r -a data_center_tmp <<< "$( grab_runs ${file_center} )"		 # CENTER, Q2=0p4, W=2p20
		    echo "Data Run Numbers: [${data_center_tmp[@]}]"
		    echo
		fi
		LOEPS=0.2860
		HIEPS=0.7810
		KIN="Q0p4W2p20_${EPSILON}e"
	    fi	    
	    ##############
	    ##############
	    ##############
	done

	# Define input and output file names
	OutDATAFilename="Analysed_Data_${KIN}"
	OutDUMMYFilename="Analysed_Dummy_${KIN}"
	OutFullAnalysisFilename="FullAnalysis_${KIN}"

	cd "${LTANAPATH}/src/setup"
	
	# Checks that array isn't empty
	if [[ ${#data_right_tmp[@]} -ne 0 ]]; then
	    echo
	    echo "Calculating data total effective charge right..."
	    PYRIGHTSTRING=$(find_production_effective_charge "${EffData}" "${data_right_tmp[*]}" "${ParticleType}" "${KIN}" "${OUTPATH}/Right_${ParticleType}_${OutDATAFilename}.root") || { if [[ "${LT_ANALYSIS_ESTIMATOR:-legacy}" == "joint_d" ]]; then exit 1; fi; }
	    arr1=()
	    arr2=()
	    arr3=()
	    arr4=()
	    arr5=()
	    arr6=()
	    arr7=()	    
	    itt=0
	    while read line; do
		itt=$((itt+1))
		# split the line into an array based on space
		IFS=' ' read -ra line_array <<< "$line"
		# store the elements in the corresponding array
		eval "arr$itt=(\"\${line_array[@]}\")"
	    done <<< "$PYRIGHTSTRING"
	    DataEffChargeValRight=("${arr1[@]}")
	    DataEffChargeErrRight=("${arr2[@]}")
	    DataEffValRight=("${arr3[@]}")
	    DataEffErrRight=("${arr4[@]}")
	    DatapThetaValRight=("${arr5[@]}")
	    DataEbeamValRight=("${arr6[@]}")
	    data_right=("${arr7[@]}")
	    if [ "${#data_right_tmp[@]}" -ne "${#data_right[@]}" ]; then
		echo "Removing bad right data runs..."
		for run in "${data_right_tmp[@]}"; do
		    if [[ ! " ${data_right[@]} " =~ " $run " ]]; then
			echo "        Removing run: $run"
		    fi
		done
	    fi
	    #echo ${DataEffChargeVal[*]}
	    # Sums the array to get the total effective charge and effective charge error
	    PYRIGHTTOTEFFCHARGE=$(python3 calcTotalEffectiveCharge.py "${DataEffChargeValRight[*]}" "${DataEffChargeErrRight[*]}")
	    arr1=()
	    arr2=()
	    itt=0
	    while read line; do
		itt=$((itt+1))
		# split the line into an array based on space
		IFS=' ' read -ra line_array <<< "$line"
		# store the elements in the corresponding array
		eval "arr$itt=(\"\${line_array[@]}\")"
	    done <<< "$PYRIGHTTOTEFFCHARGE"
	    TotDataEffChargeValRight=("${arr1[@]}")
	    TotDataEffChargeErrRight=("${arr2[@]}")
	    echo "Total Effective Charge Right: ${TotDataEffChargeValRight} mC"
	    echo "Total Effective Charge Right Relative Error: ${TotDataEffChargeErrRight}"
	    echo "Run numbers: [${data_right[@]}]"
	    #echo "Effective Charge per Run: [${DataEffChargeValRight[@]}]"
	    #echo "Effective Charge Error per Run: [${DataEffChargeErrRight[@]}]"
	    #echo "Efficiency per Run: [${DataEffValRight[@]}]"
	    #echo "Efficiency Error per Run: [${DataEffErrRight[@]}]"
	    #echo "Theta per Run: [${DatapThetaValRight[@]}]"
	    #echo "Beam Energy per Run: [${DataEbeamValRight[@]}]"
	fi

	# Checks that array isn't empty
	if [[ ${#dummy_right_tmp[@]} -ne 0 ]]; then
	    echo
	    echo "Calculating dummy total effective charge right..."
	    PYRIGHTSTRING=$(find_production_effective_charge "${EffData}" "${dummy_right_tmp[*]}" "${ParticleType}" "${KIN}" "${OUTPATH}/Right_${ParticleType}_${OutDUMMYFilename}.root") || { if [[ "${LT_ANALYSIS_ESTIMATOR:-legacy}" == "joint_d" ]]; then exit 1; fi; }
	    arr1=()
	    arr2=()
	    arr3=()
	    arr4=()
	    arr5=()
	    arr6=()
	    arr7=()	    
	    itt=0
	    while read line; do
		itt=$((itt+1))
		# split the line into an array based on space
		IFS=' ' read -ra line_array <<< "$line"
		# store the elements in the corresponding array
		eval "arr$itt=(\"\${line_array[@]}\")"
	    done <<< "$PYRIGHTSTRING"
	    DummyEffChargeValRight=("${arr1[@]}")
	    DummyEffChargeErrRight=("${arr2[@]}")
	    DummyEffValRight=("${arr3[@]}")
	    DummyEffErrRight=("${arr4[@]}")
	    DummypThetaValRight=("${arr5[@]}")
	    DummyEbeamValRight=("${arr6[@]}")
	    dummy_right=("${arr7[@]}")
	    if [ "${#dummy_right_tmp[@]}" -ne "${#dummy_right[@]}" ]; then
		echo "Removing bad right dummy runs..."
		for run in "${dummy_right_tmp[@]}"; do
		    if [[ ! " ${dummy_right[@]} " =~ " $run " ]]; then
			echo "        Removing run: $run"
		    fi
		done
	    fi
	    #echo ${DummyEffChargeVal[*]}
	    # Sums the array to get the total effective charge and effective charge error
	    PYRIGHTTOTEFFCHARGE=$(python3 calcTotalEffectiveCharge.py "${DummyEffChargeValRight[*]}" "${DummyEffChargeErrRight[*]}")
	    arr1=()
	    arr2=()
	    itt=0
	    while read line; do
		itt=$((itt+1))
		# split the line into an array based on space
		IFS=' ' read -ra line_array <<< "$line"
		# store the elements in the corresponding array
		eval "arr$itt=(\"\${line_array[@]}\")"
	    done <<< "$PYRIGHTTOTEFFCHARGE"
	    TotDummyEffChargeValRight=("${arr1[@]}")
	    TotDummyEffChargeErrRight=("${arr2[@]}")
	    echo "Total Effective Charge Right: ${TotDummyEffChargeValRight} mC"
	    echo "Total Effective Charge Right Relative Error: ${TotDummyEffChargeErrRight}"
	    echo "Run numbers: [${dummy_right[@]}]"
	    #echo "Effective Charge per Run: [${DummyEffChargeValRight[@]}]"
	    #echo "Effective Charge Error per Run: [${DummyEffChargeErrRight[@]}]"
	    #echo "Efficiency per Run: [${DummyEffValRight[@]}]"
	    #echo "Efficiency Error per Run: [${DummyEffErrRight[@]}]"
	    #echo "Theta per Run: [${DummypThetaValRight[@]}]"
	    #echo "Beam Energy per Run: [${DummyEbeamValRight[@]}]"
	fi

	# Checks that array isn't empty
	if [[ ${#data_left_tmp[@]} -ne 0 ]]; then
	    echo
	    echo "Calculating data total effective charge left..."
	    PYLEFTSTRING=$(find_production_effective_charge "${EffData}" "${data_left_tmp[*]}" "${ParticleType}" "${KIN}" "${OUTPATH}/Left_${ParticleType}_${OutDATAFilename}.root") || { if [[ "${LT_ANALYSIS_ESTIMATOR:-legacy}" == "joint_d" ]]; then exit 1; fi; }
	    arr1=()
	    arr2=()
	    arr3=()
	    arr4=()
	    arr5=()
	    arr6=()
	    arr7=()	    
	    itt=0
	    while read line; do
		itt=$((itt+1))
		# split the line into an array based on space
		IFS=' ' read -ra line_array <<< "$line"
		# store the elements in the corresponding array
		eval "arr$itt=(\"\${line_array[@]}\")"
	    done <<< "$PYLEFTSTRING"
	    DataEffChargeValLeft=("${arr1[@]}")
	    DataEffChargeErrLeft=("${arr2[@]}")
	    DataEffValLeft=("${arr3[@]}")
	    DataEffErrLeft=("${arr4[@]}")
	    DatapThetaValLeft=("${arr5[@]}")
	    DataEbeamValLeft=("${arr6[@]}")
	    data_left=("${arr7[@]}")
	    if [ "${#data_left_tmp[@]}" -ne "${#data_left[@]}" ]; then
		echo "Removing bad left data runs..."
		for run in "${data_left_tmp[@]}"; do
		    if [[ ! " ${data_left[@]} " =~ " $run " ]]; then
			echo "        Removing run: $run"
		    fi
		done
	    fi
	    #echo ${DataEffChargeVal[*]}
	    # Sums the array to get the total effective charge and effective charge error
	    PYLEFTTOTEFFCHARGE=$(python3 calcTotalEffectiveCharge.py "${DataEffChargeValLeft[*]}" "${DataEffChargeErrLeft[*]}")
	    arr1=()
	    arr2=()
	    itt=0
	    while read line; do
		itt=$((itt+1))
		# split the line into an array based on space
		IFS=' ' read -ra line_array <<< "$line"
		# store the elements in the corresponding array
		eval "arr$itt=(\"\${line_array[@]}\")"
	    done <<< "$PYLEFTTOTEFFCHARGE"
	    TotDataEffChargeValLeft=("${arr1[@]}")
	    TotDataEffChargeErrLeft=("${arr2[@]}")
	    echo "Total Effective Charge Left: ${TotDataEffChargeValLeft} mC"
	    echo "Total Effective Charge Left Relative Error: ${TotDataEffChargeErrLeft}"
	    echo "Run numbers: [${data_left[@]}]"
	    #echo "Effective Charge per Run: [${DataEffChargeValLeft[@]}]"
	    #echo "Effective Charge Error per Run: [${DataEffChargeErrLeft[@]}]"
	    #echo "Efficiency per Run: [${DataEffValLeft[@]}]"
	    #echo "Efficiency Error per Run: [${DataEffErrLeft[@]}]"
	    #echo "Theta per Run: [${DatapThetaValLeft[@]}]"
	    #echo "Beam Energy per Run: [${DataEbeamValLeft[@]}]"
	fi

	# Checks that array isn't empty
	if [[ ${#dummy_left_tmp[@]} -ne 0 ]]; then
	    echo
	    echo "Calculating dummy total effective charge left..."
	    PYLEFTSTRING=$(find_production_effective_charge "${EffData}" "${dummy_left_tmp[*]}" "${ParticleType}" "${KIN}" "${OUTPATH}/Left_${ParticleType}_${OutDUMMYFilename}.root") || { if [[ "${LT_ANALYSIS_ESTIMATOR:-legacy}" == "joint_d" ]]; then exit 1; fi; }
	    arr1=()
	    arr2=()
	    arr3=()
	    arr4=()
	    arr5=()
	    arr6=()
	    arr7=()	    
	    itt=0
	    while read line; do
		itt=$((itt+1))
		# split the line into an array based on space
		IFS=' ' read -ra line_array <<< "$line"
		# store the elements in the corresponding array
		eval "arr$itt=(\"\${line_array[@]}\")"
	    done <<< "$PYLEFTSTRING"
	    DummyEffChargeValLeft=("${arr1[@]}")
	    DummyEffChargeErrLeft=("${arr2[@]}")
	    DummyEffValLeft=("${arr3[@]}")
	    DummyEffErrLeft=("${arr4[@]}")
	    DummypThetaValLeft=("${arr5[@]}")
	    DummyEbeamValLeft=("${arr6[@]}")
	    dummy_left=("${arr7[@]}")
	    if [ "${#dummy_left_tmp[@]}" -ne "${#dummy_left[@]}" ]; then
		echo "Removing bad left dummy runs..."
		for run in "${dummy_left_tmp[@]}"; do
		    if [[ ! " ${dummy_left[@]} " =~ " $run " ]]; then
			echo "        Removing run: $run"
		    fi
		done
	    fi
	    #echo ${DummyEffChargeVal[*]}
	    # Sums the array to get the total effective charge and effective charge error
	    PYLEFTTOTEFFCHARGE=$(python3 calcTotalEffectiveCharge.py "${DummyEffChargeValLeft[*]}" "${DummyEffChargeErrLeft[*]}")
	    arr1=()
	    arr2=()
	    itt=0
	    while read line; do
		itt=$((itt+1))
		# split the line into an array based on space
		IFS=' ' read -ra line_array <<< "$line"
		# store the elements in the corresponding array
		eval "arr$itt=(\"\${line_array[@]}\")"
	    done <<< "$PYLEFTTOTEFFCHARGE"
	    TotDummyEffChargeValLeft=("${arr1[@]}")
	    TotDummyEffChargeErrLeft=("${arr2[@]}")
	    echo "Total Effective Charge Left: ${TotDummyEffChargeValLeft} mC"
	    echo "Total Effective Charge Left Relative Error: ${TotDummyEffChargeErrLeft}"
	    echo "Run numbers: [${dummy_left[@]}]"
	    #echo "Effective Charge per Run: [${DummyEffChargeValLeft[@]}]"
	    #echo "Effective Charge Error per Run: [${DummyEffChargeErrLeft[@]}]"
	    #echo "Efficiency per Run: [${DummyEffValLeft[@]}]"
	    #echo "Efficiency Error per Run: [${DummyEffErrLeft[@]}]"
	    #echo "Theta per Run: [${DummypThetaValLeft[@]}]"
	    #echo "Beam Energy per Run: [${DummyEbeamValLeft[@]}]"
	fi

	# Checks that array isn't empty
	if [[ ${#data_center_tmp[@]} -ne 0 ]]; then
	    echo
	    echo "Calculating data total effective charge center..."
	    PYCENTERSTRING=$(find_production_effective_charge "${EffData}" "${data_center_tmp[*]}" "${ParticleType}" "${KIN}" "${OUTPATH}/Center_${ParticleType}_${OutDATAFilename}.root") || { if [[ "${LT_ANALYSIS_ESTIMATOR:-legacy}" == "joint_d" ]]; then exit 1; fi; }
	    arr1=()
	    arr2=()
	    arr3=()
	    arr4=()
	    arr5=()
	    arr6=()
	    arr7=()	    
	    itt=0
	    while read line; do
		itt=$((itt+1))
		# split the line into an array based on space
		IFS=' ' read -ra line_array <<< "$line"
		# store the elements in the corresponding array
		eval "arr$itt=(\"\${line_array[@]}\")"
	    done <<< "$PYCENTERSTRING"
	    DataEffChargeValCenter=("${arr1[@]}")
	    DataEffChargeErrCenter=("${arr2[@]}")
	    DataEffValCenter=("${arr3[@]}")
	    DataEffErrCenter=("${arr4[@]}")
	    DatapThetaValCenter=("${arr5[@]}")
	    DataEbeamValCenter=("${arr6[@]}")
	    data_center=("${arr7[@]}")
	    if [ "${#data_center_tmp[@]}" -ne "${#data_center[@]}" ]; then
		echo "Removing bad center data runs..."
		for run in "${data_center_tmp[@]}"; do
		    if [[ ! " ${data_center[@]} " =~ " $run " ]]; then
			echo "        Removing run: $run"
		    fi
		done
	    fi
	    #echo ${DataEffChargeVal[*]}
	    # Sums the array to get the total effective charge and effective charge error
	    PYCENTERTOTEFFCHARGE=$(python3 calcTotalEffectiveCharge.py "${DataEffChargeValCenter[*]}" "${DataEffChargeErrCenter[*]}")
	    arr1=()
	    arr2=()
	    itt=0
	    while read line; do
		itt=$((itt+1))
		# split the line into an array based on space
		IFS=' ' read -ra line_array <<< "$line"
		# store the elements in the corresponding array
		eval "arr$itt=(\"\${line_array[@]}\")"
	    done <<< "$PYCENTERTOTEFFCHARGE"
	    TotDataEffChargeValCenter=("${arr1[@]}")
	    TotDataEffChargeErrCenter=("${arr2[@]}")
	    echo "Total Effective Charge Center: ${TotDataEffChargeValCenter} mC"
	    echo "Total Effective Charge Center Relative Error: ${TotDataEffChargeErrCenter}"
	    echo "Run numbers: [${data_center[@]}]"
	    #echo "Effective Charge per Run: [${DataEffChargeValCenter[@]}]"
	    #echo "Effective Charge Error per Run: [${DataEffChargeErrCenter[@]}]"
	    #echo "Efficiency per Run: [${DataEffValCenter[@]}]"
	    #echo "Efficiency Error per Run: [${DataEffErrCenter[@]}]"
	    #echo "Theta per Run: [${DatapThetaValCenter[@]}]"
	    #echo "Beam Energy per Run: [${DataEbeamValCenter[@]}]"
	fi

	# Checks that array isn't empty
	if [[ ${#dummy_center_tmp[@]} -ne 0 ]]; then
	    echo
	    echo "Calculating dummy total effective charge center..."
	    PYCENTERSTRING=$(find_production_effective_charge "${EffData}" "${dummy_center_tmp[*]}" "${ParticleType}" "${KIN}" "${OUTPATH}/Center_${ParticleType}_${OutDUMMYFilename}.root") || { if [[ "${LT_ANALYSIS_ESTIMATOR:-legacy}" == "joint_d" ]]; then exit 1; fi; }
	    arr1=()
	    arr2=()
	    arr3=()
	    arr4=()
	    arr5=()
	    arr6=()
	    arr7=()	    
	    itt=0
	    while read line; do
		itt=$((itt+1))
		# split the line into an array based on space
		IFS=' ' read -ra line_array <<< "$line"
		# store the elements in the corresponding array
		eval "arr$itt=(\"\${line_array[@]}\")"
	    done <<< "$PYCENTERSTRING"
	    DummyEffChargeValCenter=("${arr1[@]}")
	    DummyEffChargeErrCenter=("${arr2[@]}")
	    DummyEffValCenter=("${arr3[@]}")
	    DummyEffErrCenter=("${arr4[@]}")
	    DummypThetaValCenter=("${arr5[@]}")
	    DummyEbeamValCenter=("${arr6[@]}")
	    dummy_center=("${arr7[@]}")
	    if [ "${#dummy_center_tmp[@]}" -ne "${#dummy_center[@]}" ]; then
		echo "Removing bad center dummy runs..."
		for run in "${dummy_center_tmp[@]}"; do
		    if [[ ! " ${dummy_center[@]} " =~ " $run " ]]; then
			echo "        Removing run: $run"
		    fi
		done
	    fi
	    #echo ${DummyEffChargeVal[*]}
	    # Sums the array to get the total effective charge and effective charge error
	    PYCENTERTOTEFFCHARGE=$(python3 calcTotalEffectiveCharge.py "${DummyEffChargeValCenter[*]}" "${DummyEffChargeErrCenter[*]}")
	    arr1=()
	    arr2=()
	    itt=0
	    while read line; do
		itt=$((itt+1))
		# split the line into an array based on space
		IFS=' ' read -ra line_array <<< "$line"
		# store the elements in the corresponding array
		eval "arr$itt=(\"\${line_array[@]}\")"
	    done <<< "$PYCENTERTOTEFFCHARGE"
	    TotDummyEffChargeValCenter=("${arr1[@]}")
	    TotDummyEffChargeErrCenter=("${arr2[@]}")
	    echo "Total Effective Charge Center: ${TotDummyEffChargeValCenter} mC"
	    echo "Total Effective Charge Center Relative Error: ${TotDummyEffChargeErrCenter}"
	    echo "Run numbers: [${dummy_center[@]}]"
	    #echo "Effective Charge per Run: [${DummyEffChargeValCenter[@]}]"
	    #echo "Effective Charge Error per Run: [${DummyEffChargeErrCenter[@]}]"
	    #echo "Efficiency per Run: [${DummyEffValCenter[@]}]"
	    #echo "Efficiency Error per Run: [${DummyEffErrCenter[@]}]"
	    #echo "Theta per Run: [${DummypThetaValCenter[@]}]"
	    #echo "Beam Energy per Run: [${DummyEbeamValCenter[@]}]"
	fi	
	
	if [ $j = "low" ]; then
	    cd "${LTANAPATH}/src/setup"
	    echo
	    echo "Redefining model cross-section model definitions..."
	    echo
	    python3 set_sig_fortran.py ${Q2} ${W} ${ParticleType} ${POL}	
	    echo
	    echo "Finding t/phi bins for low epsilon..."
		else
		    echo
		    echo "Using low epsilon t/phi bins for high epsilon..."
		fi

			cd "${LTANAPATH}/src"

		# Preserve the fully quoted invocation while both epsilons are prepared.
		# The actual production calls occur only after their shared raw-support
		# preflight below has published one canonical interval pair.
		if [ ${#data_right[@]} -eq 0 ]; then
		    main_args=( ${KIN} ${W} ${Q2} ${LOEPS} ${HIEPS} ${OutDATAFilename} ${OutDUMMYFilename} ${OutFullAnalysisFilename} ${ANALYSIS_CONFIG_SENTINEL} ${ANALYSIS_CONFIG_SENTINEL} ${ANALYSIS_CONFIG_SENTINEL} ${ANALYSIS_CONFIG_SENTINEL} ${ANALYSIS_CONFIG_SENTINEL} ${ANALYSIS_CONFIG_SENTINEL} "0" "${data_left[*]}" "${data_center[*]}" "0" ${TotDataEffChargeValLeft} ${TotDataEffChargeValCenter} "0" ${TotDummyEffChargeValLeft} ${TotDummyEffChargeValCenter} "0" ${TotDataEffChargeErrLeft} ${TotDataEffChargeErrCenter} "0" ${TotDummyEffChargeErrLeft} ${TotDummyEffChargeErrCenter} "0" "${DataEffValLeft[*]}" "${DataEffValCenter[*]}" "0" "${DataEffErrLeft[*]}" "${DataEffErrCenter[*]}" ${EffData} ${ParticleType} $j "0" "${DatapThetaValLeft[*]}" "${DatapThetaValCenter[*]}" "0" "${DataEbeamValLeft[*]}" "${DataEbeamValCenter[*]}" ${POL} ${formatted_date} ${DEBUG} )
		else
		    main_args=( ${KIN} ${W} ${Q2} ${LOEPS} ${HIEPS} ${OutDATAFilename} ${OutDUMMYFilename} ${OutFullAnalysisFilename} ${ANALYSIS_CONFIG_SENTINEL} ${ANALYSIS_CONFIG_SENTINEL} ${ANALYSIS_CONFIG_SENTINEL} ${ANALYSIS_CONFIG_SENTINEL} ${ANALYSIS_CONFIG_SENTINEL} ${ANALYSIS_CONFIG_SENTINEL} "${data_right[*]}" "${data_left[*]}" "${data_center[*]}" ${TotDataEffChargeValRight} ${TotDataEffChargeValLeft} ${TotDataEffChargeValCenter} ${TotDummyEffChargeValRight} ${TotDummyEffChargeValLeft} ${TotDummyEffChargeValCenter} ${TotDataEffChargeErrRight} ${TotDataEffChargeErrLeft} ${TotDataEffChargeErrCenter} ${TotDummyEffChargeErrRight} ${TotDummyEffChargeErrLeft} ${TotDummyEffChargeErrCenter} "${DataEffValRight[*]}" "${DataEffValLeft[*]}" "${DataEffValCenter[*]}" "${DataEffErrRight[*]}" "${DataEffErrLeft[*]}" "${DataEffErrCenter[*]}" ${EffData} ${ParticleType} $j "${DatapThetaValRight[*]}" "${DatapThetaValLeft[*]}" "${DatapThetaValCenter[*]}" "${DataEbeamValRight[*]}" "${DataEbeamValLeft[*]}" "${DataEbeamValCenter[*]}" ${POL} ${formatted_date} ${DEBUG} )
		fi
		if [ "$j" = "low" ]; then
		    main_args_low=( "${main_args[@]}" )
		else
		    main_args_high=( "${main_args[@]}" )
		fi

# For pion, center only	
#	if [ ${#data_right[@]} -eq 0 ]; then
#	    python3 main.py ${KIN} ${W} ${Q2} ${LOEPS} ${HIEPS} ${OutDATAFilename} ${OutDUMMYFilename} ${OutFullAnalysisFilename} ${TMIN} ${TMAX} ${MissMassMin} ${MissMassMax} ${NumtBins} ${NumPhiBins} "0" #"${data_left[*]}" "${data_center[*]}" "0" "0" ${TotDataEffChargeValCenter} "0" "0" ${TotDummyEffChargeValCenter} "0" "0" ${TotDataEffChargeErrCenter} "0" "0" ${TotDummyEffChargeErrCenter} "0" "0" #"${DataEffValCenter[*]}" "0" "0" "${DataEffErrCenter[*]}" ${EffData} ${ParticleType} $j "0" "0" "${DatapThetaValCenter[*]}" "0" "0" "${DataEbeamValCenter[*]}" ${POL} ${formatted_date} ${DEBUG}
#	    # Check the exit status of the Python script
#	    if [ $? -ne 0 ]; then
#		echo
#		echo
#		echo "1 ERROR: Python script failed!"
#		echo "       See error above..."
#		exit 1
#	    fi
#	else
#	    python3 main.py ${KIN} ${W} ${Q2} ${LOEPS} ${HIEPS} ${OutDATAFilename} ${OutDUMMYFilename} ${OutFullAnalysisFilename} ${TMIN} ${TMAX} ${MissMassMin} ${MissMassMax} ${NumtBins} ${NumPhiBins} "0" #"${data_left[*]}" "${data_center[*]}" "0" "0" ${TotDataEffChargeValCenter} "0" "0" ${TotDummyEffChargeValCenter} "0" "0" ${TotDataEffChargeErrCenter} "0" "0" ${TotDummyEffChargeErrCenter} "0" "0" #"${DataEffValCenter[*]}" "0" "0" "${DataEffErrCenter[*]}" ${EffData} ${ParticleType} $j "0" "0" "${DatapThetaValCenter[*]}" "0" "0" "${DataEbeamValCenter[*]}" ${POL} ${formatted_date} ${DEBUG}
#	    # Check the exit status of the Python script
#	    if [ $? -ne 0 ]; then
#		echo
#		echo
#		echo "1 ERROR: Python script failed!"
#		echo "       See error above..."
#		exit 1
#	    fi
#	fi	
	
	    done

	    # Both epsilon input bundles now exist.  Capture only the canonical raw
	    # selected records, resolve the finest common phi grid once, then run the
	    # two independent analyses against that paired metadata.
	    cd "${LTANAPATH}/src"
	    if [ "$ParticleType" = "kaon" ]; then
		preflight_dir=$(mktemp -d "${TMPDIR:-/tmp}/kaonlt_canonical_preflight.XXXXXX")
		low_capture="${preflight_dir}/low.npz"
		high_capture="${preflight_dir}/high.npz"
		EPSILON="low"
		export_background_sample_paths "${Q2}" "${W}" "${EPSILON}"
		LT_ANALYSIS_CANONICAL_PREPASS_CAPTURE="${low_capture}" python3 main.py "${main_args_low[@]}" || exit 1
		EPSILON="high"
		export_background_sample_paths "${Q2}" "${W}" "${EPSILON}"
		LT_ANALYSIS_CANONICAL_PREPASS_CAPTURE="${high_capture}" python3 main.py "${main_args_high[@]}" || exit 1
		python3 utility/shared_canonical_binning_preflight.py "${Q2}" "${W}" "${ParticleType}" "${low_capture}" "${high_capture}" || exit 1
	    fi
	    for j in "low" "high"; do
		EPSILON="$j"
		export_background_sample_paths "${Q2}" "${W}" "${EPSILON}"
		if [ "$j" = "low" ]; then
		    if [[ $d_flag = "true" && "${LT_ANALYSIS_PION_HIGH_EPSILON_COMPARISON:-}" == "1" ]]; then
			LT_ANALYSIS_DEBUG_LEFT_LOW= python3 main.py "${main_args_low[@]}" || exit 1
			echo
			echo "All available low-epsilon settings completed in debug mode."
			continue
		    fi
		    if [[ $d_flag = "true" ]]; then
			LT_ANALYSIS_DEBUG_LEFT_LOW= python3 main.py "${main_args_low[@]}" || exit 1
			echo
			echo "All available low-epsilon settings completed in debug mode."
			echo "Full high-epsilon processing is intentionally skipped in -d debug mode."
			exit 0
		    fi
		    python3 main.py "${main_args_low[@]}" || exit 1
		else
		    python3 main.py "${main_args_high[@]}" || exit 1
		fi
		echo
		echo "${j^} Epsilon Completed!"
	    done
elif [[ $i_flag = "true" && $a_flag != "true" ]]; then
    # Run for N iterations
    for ((iter=1; iter<=iterations; iter++)); do
	echo
	echo "=================================="
	echo "Running for iteration ${iter}/${iterations}"
	echo "=================================="
	echo

	# Find new date for each iteration
	# - `date` is a command that prints or sets the system date and time.
	# - `+%H` extracts the hour in 24-hour format.
	# - `+%M` extracts the minute.
	# - `+%S` extracts the second.
	# - `+%Y` extracts the year.
	# - `+%B` extracts the full month name.
	# - `%d` extracts the day of the month.
	formatted_date=$(date +%Y%B%d_H%HM%MS%S)
	
	# Need to rerun loop separately so that the combined files for high and low epsilon exists for diamond cut script
	declare -a EPS=("low" "high")
	for j in "${EPS[@]}"
	do

	    # Redefine epsilon based on loop
	    EPSILON=$j

	    # Function that calls python script to grab run numbers
	    grab_runs () {
		RunList=$1
		# Location of list of run lists
		INPDIR="${UTILPATH}/run_list/${ANATYPE}LT/${RunList}"
		if [[ -e $INPDIR ]]; then
		    cd "${LTANAPATH}/src/setup"
		    RunNumArr=$(python3 getRunNumbers.py $INPDIR)
		    echo $RunNumArr
		else
		    exit
		fi
	    }

	    echo
	    echo "---------------------------------------------------------"
	    echo
	    echo "${formatted_date}"
	    echo
	    echo "Running weight iteration analysis for Q2=${Q2}, W=${W}, ${EPSILON} setting..."
	    echo
	    echo "                       Iteration: ${iter}/${iterations}"
	    echo "                       Binning/ranges: resolved by background_config.py"
	    echo
	    echo "---------------------------------------------------------"
	    echo

	    data_right=()
	    data_left=()
	    data_center=()
	    dummy_right=()
	    dummy_left=()
	    dummy_center=()
	    # Get run numbers for left, right, and, center settings
	    declare -a PHI=("RIGHT" "LEFT" "CENTER")
	    for i in "${PHI[@]}"
	    do
		##############
		# HARD CODED #
		##############
		if [[ $Q2 = "5p5" && $W = "3p02" ]]; then
		    if [[ $i = "RIGHT" ]]; then
			# Define run list based off kinematics selected
			file_right_dummy="Q5p5W3p02right_${EPSILON}e_dummy"
			file_right="Q5p5W3p02right_${EPSILON}e"
			echo "Reading in run numbers for right file ${file_right_dummy}..."
			# Converts python output to bash array
			IFS=', ' read -r -a dummy_right <<< "$( grab_runs ${file_right_dummy} )"             # RIGHT, Q2=5p5, W=3p02
			echo "Dummy Run Numbers: [${dummy_right[@]}]"
			echo
			echo "Reading in run numbers for right file ${file_right}..."
			IFS=', ' read -r -a data_right <<< "$( grab_runs ${file_right} )"             # RIGHT, Q2=5p5, W=3p02
			echo "Data Run Numbers: [${data_right[@]}]"
			echo
		    elif [[ $i = "LEFT" ]]; then
			file_left_dummy="Q5p5W3p02left_${EPSILON}e_dummy"
			file_left="Q5p5W3p02left_${EPSILON}e"
			echo "Reading in run numbers for left file ${file_left_dummy}..."
			IFS=', ' read -r -a dummy_left <<< "$( grab_runs ${file_left_dummy} )"             # LEFT, Q2=5p5, W=3p02
			echo "Dummy Run Numbers: [${dummy_left[@]}]"
			echo
			echo "Reading in run numbers for left file ${file_left}..."
			IFS=', ' read -r -a data_left <<< "$( grab_runs ${file_left} )"		 # LEFT, Q2=5p5, W=3p02
			echo "Data Run Numbers: [${data_left[@]}]"
			echo
		    elif [[ $i = "CENTER" ]]; then
			file_center_dummy="Q5p5W3p02center_${EPSILON}e_dummy"
			file_center="Q5p5W3p02center_${EPSILON}e"
			echo "Reading in run numbers for center file ${file_center_dummy}..."
			IFS=', ' read -r -a dummy_center <<< "$( grab_runs ${file_center_dummy} )"             # CENTER, Q2=5p5, W=3p02
			echo "Dummy Run Numbers: [${dummy_center[@]}]"
			echo
			echo "Reading in run numbers for center file ${file_center}..."
			IFS=', ' read -r -a data_center <<< "$( grab_runs ${file_center} )"		 # CENTER, Q2=5p5, W=3p02
			echo "Data Run Numbers: [${data_center[@]}]"
			echo
		    fi
		    LOEPS=0.1838
		    HIEPS=0.5291
		    KIN="Q5p5W3p02_${EPSILON}e"
		fi

		if [[ $Q2 = "4p4" && $W = "2p74" ]]; then
		    if [[ $i = "RIGHT" ]]; then
			file_right_dummy="Q4p4W2p74right_${EPSILON}e_dummy"
			file_right="Q4p4W2p74right_${EPSILON}e"
			echo "Reading in run numbers for right file ${file_right_dummy}..."
			IFS=', ' read -r -a dummy_right <<< "$( grab_runs ${file_right_dummy} )"             # RIGHT, Q2=4p4, W=2p74
			echo "Dummy Run Numbers: [${dummy_right[@]}]"
			echo
			echo "Reading in run numbers for right file ${file_right}..."
			IFS=', ' read -r -a data_right <<< "$( grab_runs ${file_right} )"		 # RIGHT, Q2=4p4, W=2p74
			echo "Data Run Numbers: [${data_right[@]}]"
			echo
		    elif [[ $i = "LEFT" ]]; then
			file_left_dummy="Q4p4W2p74left_${EPSILON}e_dummy"
			file_left="Q4p4W2p74left_${EPSILON}e"
			echo "Reading in run numbers for left file ${file_left_dummy}..."
			IFS=', ' read -r -a dummy_left <<< "$( grab_runs ${file_left_dummy} )"             # LEFT, Q2=4p4, W=2p74
			echo "Dummy Run Numbers: [${dummy_left[@]}]"
			echo
			echo "Reading in run numbers for left file ${file_left}..."
			IFS=', ' read -r -a data_left <<< "$( grab_runs ${file_left} )"		 # LEFT, Q2=4p4, W=2p74
			echo "Data Run Numbers: [${data_left[@]}]"
			echo
		    elif [[ $i = "CENTER" ]]; then
			file_center_dummy="Q4p4W2p74center_${EPSILON}e_dummy"
			file_center="Q4p4W2p74center_${EPSILON}e"
			echo "Reading in run numbers for center file ${file_center_dummy}..."
			IFS=', ' read -r -a dummy_center <<< "$( grab_runs ${file_center_dummy} )"             # CENTER, Q2=4p4, W=2p74
			echo "Dummy Run Numbers: [${dummy_center[@]}]"
			echo
			echo "Reading in run numbers for center file ${file_center}..."
			IFS=', ' read -r -a data_center <<< "$( grab_runs ${file_center} )"		 # CENTER, Q2=4p4, W=2p74
			echo "Data Run Numbers: [${data_center[@]}]"
			echo
		    fi
		    LOEPS=0.4805
		    HIEPS=0.7148
		    KIN="Q4p4W2p74_${EPSILON}e"
		fi

		if [[ $Q2 = "3p0" && $W = "3p14" ]]; then
		    if [[ $i = "RIGHT" ]]; then
			file_right_dummy="Q3p0W3p14right_${EPSILON}e_dummy"
			file_right="Q3p0W3p14right_${EPSILON}e"
			echo "Reading in run numbers for right file ${file_right_dummy}..."
			IFS=', ' read -r -a dummy_right <<< "$( grab_runs ${file_right_dummy} )"             # RIGHT, Q2=3p0, W=3p14
			echo "Dummy Run Numbers: [${dummy_right[@]}]"
			echo
			echo "Reading in run numbers for right file ${file_right}..."
			IFS=', ' read -r -a data_right <<< "$( grab_runs ${file_right} )"		 # RIGHT, Q2=3p0, W=3p14
			echo "Data Run Numbers: [${data_right[@]}]"
			echo
		    elif [[ $i = "LEFT" ]]; then
			file_left_dummy="Q3p0W3p14left_${EPSILON}e_dummy"
			file_left="Q3p0W3p14left_${EPSILON}e"
			echo "Reading in run numbers for left file ${file_left_dummy}..."
			IFS=', ' read -r -a dummy_left <<< "$( grab_runs ${file_left_dummy} )"             # LEFT, Q2=3p0, W=3p14
			echo "Dummy Run Numbers: [${dummy_left[@]}]"
			echo
			echo "Reading in run numbers for left file ${file_left}..."
			IFS=', ' read -r -a data_left <<< "$( grab_runs ${file_left} )"		 # LEFT, Q2=3p0, W=3p14
			echo "Data Run Numbers: [${data_left[@]}]"
			echo
		    elif [[ $i = "CENTER" ]]; then
			file_center_dummy="Q3p0W3p14center_${EPSILON}e_dummy"
			file_center="Q3p0W3p14center_${EPSILON}e"
			echo "Reading in run numbers for center file ${file_center_dummy}..."
			IFS=', ' read -r -a dummy_center <<< "$( grab_runs ${file_center_dummy} )"             # CENTER, Q2=3p0, W=3p14
			echo "Dummy Run Numbers: [${dummy_center[@]}]"
			echo
			echo "Reading in run numbers for center file ${file_center}..."
			IFS=', ' read -r -a data_center <<< "$( grab_runs ${file_center} )"		 # CENTER, Q2=3p0, W=3p14
			echo "Data Run Numbers: [${data_center[@]}]"
			echo
		    fi
		    LOEPS=0.3935
		    HIEPS=0.6668
		    KIN="Q3p0W3p14_${EPSILON}e"
		fi

		if [[ $Q2 = "3p0" && $W = "2p32" ]]; then
		    if [[ $i = "RIGHT" ]]; then
			file_right_dummy="Q3p0W2p32right_${EPSILON}e_dummy"
			file_right="Q3p0W2p32right_${EPSILON}e"
			echo "Reading in run numbers for right file ${file_right_dummy}..."
			IFS=', ' read -r -a dummy_right <<< "$( grab_runs ${file_right_dummy} )"             # RIGHT, Q2=3p0, W=2p32
			echo "Dummy Run Numbers: [${dummy_right[@]}]"
			echo
			echo "Reading in run numbers for right file ${file_right}..."
			IFS=', ' read -r -a data_right <<< "$( grab_runs ${file_right} )"		 # RIGHT, Q2=3p0, W=2p32
			echo "Data Run Numbers: [${data_right[@]}]"
			echo
		    elif [[ $i = "LEFT" ]]; then
			file_left_dummy="Q3p0W2p32left_${EPSILON}e_dummy"
			file_left="Q3p0W2p32left_${EPSILON}e"
			echo "Reading in run numbers for left file ${file_left_dummy}..."
			IFS=', ' read -r -a dummy_left <<< "$( grab_runs ${file_left_dummy} )"             # LEFT, Q2=3p0, W=2p32
			echo "Dummy Run Numbers: [${dummy_left[@]}]"
			echo
			echo "Reading in run numbers for left file ${file_left}..."
			IFS=', ' read -r -a data_left <<< "$( grab_runs ${file_left} )"		 # LEFT, Q2=3p0, W=2p32
			echo "Data Run Numbers: [${data_left[@]}]"
			echo
		    elif [[ $i = "CENTER" ]]; then
			file_center_dummy="Q3p0W2p32center_${EPSILON}e_dummy"
			file_center="Q3p0W2p32center_${EPSILON}e"
			echo "Reading in run numbers for center file ${file_center_dummy}..."
			IFS=', ' read -r -a dummy_center <<< "$( grab_runs ${file_center_dummy} )"             # CENTER, Q2=3p0, W=2p32
			echo "Dummy Run Numbers: [${dummy_center[@]}]"
			echo
			echo "Reading in run numbers for center file ${file_center}..."
			IFS=', ' read -r -a data_center <<< "$( grab_runs ${file_center} )"		 # CENTER, Q2=3p0, W=2p32
			echo "Data Run Numbers: [${data_center[@]}]"
			echo
		    fi
		    LOEPS=0.5736
		    HIEPS=0.8791
		    KIN="Q3p0W2p32_${EPSILON}e"
		fi

		if [[ $Q2 = "2p1" && $W = "2p95" ]]; then
		    if [[ $i = "RIGHT" ]]; then
			file_right_dummy="Q2p1W2p95right_${EPSILON}e_dummy"
			file_right="Q2p1W2p95right_${EPSILON}e"
			echo "Reading in run numbers for right file ${file_right_dummy}..."
			IFS=', ' read -r -a dummy_right <<< "$( grab_runs ${file_right_dummy} )"             # RIGHT, Q2=2p1, W=2p95
			echo "Dummy Run Numbers: [${dummy_right[@]}]"
			echo
			echo "Reading in run numbers for right file ${file_right}..."
			IFS=', ' read -r -a data_right <<< "$( grab_runs ${file_right} )"		 # RIGHT, Q2=2p1, W=2p95
			echo "Data Run Numbers: [${data_right[@]}]"
			echo
		    elif [[ $i = "LEFT" ]]; then
			file_left_dummy="Q2p1W2p95left_${EPSILON}e_dummy"
			file_left="Q2p1W2p95left_${EPSILON}e"
			echo "Reading in run numbers for left file ${file_left_dummy}..."
			IFS=', ' read -r -a dummy_left <<< "$( grab_runs ${file_left_dummy} )"             # LEFT, Q2=2p1, W=2p95
			echo "Dummy Run Numbers: [${dummy_left[@]}]"
			echo
			echo "Reading in run numbers for left file ${file_left}..."
			IFS=', ' read -r -a data_left <<< "$( grab_runs ${file_left} )"		 # LEFT, Q2=2p1, W=2p95
			echo "Data Run Numbers: [${data_left[@]}]"
			echo
		    elif [[ $i = "CENTER" ]]; then
			file_center_dummy="Q2p1W2p95center_${EPSILON}e_dummy"
			file_center="Q2p1W2p95center_${EPSILON}e"
			echo "Reading in run numbers for center file ${file_center_dummy}..."
			IFS=', ' read -r -a dummy_center <<< "$( grab_runs ${file_center_dummy} )"             # CENTER, Q2=2p1, W=2p95
			echo "Dummy Run Numbers: [${dummy_center[@]}]"
			echo
			echo "Reading in run numbers for center file ${file_center}..."
			IFS=', ' read -r -a data_center <<< "$( grab_runs ${file_center} )"		 # CENTER, Q2=2p1, W=2p95
			echo "Data Run Numbers: [${data_center[@]}]"
			echo
		    fi
		    LOEPS=0.2477
		    HIEPS=0.7864
		    KIN="Q2p1W2p95_${EPSILON}e"
		fi

		if [[ $Q2 = "0p5" && $W = "2p40" ]]; then
		    if [[ $i = "RIGHT" ]]; then
			file_right_dummy="Q0p5W2p40right_${EPSILON}e_dummy"
			file_right="Q0p5W2p40right_${EPSILON}e"
			echo "Reading in run numbers for right file ${file_right_dummy}..."
			IFS=', ' read -r -a dummy_right <<< "$( grab_runs ${file_right_dummy} )"             # RIGHT, Q2=0p5, W=2p40
			echo "Dummy Run Numbers: [${dummy_right[@]}]"
			echo
			echo "Reading in run numbers for right file ${file_right}..."
			IFS=', ' read -r -a data_right <<< "$( grab_runs ${file_right} )"		 # RIGHT, Q2=0p5, W=2p40
			echo "Data Run Numbers: [${data_right[@]}]"
			echo
		    elif [[ $i = "LEFT" ]]; then
			file_left_dummy="Q0p5W2p40left_${EPSILON}e_dummy"
			file_left="Q0p5W2p40left_${EPSILON}e"
			echo "Reading in run numbers for left file ${file_left_dummy}..."
			IFS=', ' read -r -a dummy_left <<< "$( grab_runs ${file_left_dummy} )"             # LEFT, Q2=0p5, W=2p40
			echo "Dummy Run Numbers: [${dummy_left[@]}]"
			echo
			echo "Reading in run numbers for left file ${file_left}..."
			IFS=', ' read -r -a data_left <<< "$( grab_runs ${file_left} )"		 # LEFT, Q2=0p5, W=2p40
			echo "Data Run Numbers: [${data_left[@]}]"
			echo
		    elif [[ $i = "CENTER" ]]; then
			file_center_dummy="Q0p5W2p40center_${EPSILON}e_dummy"
			file_center="Q0p5W2p40center_${EPSILON}e"
			echo "Reading in run numbers for center file ${file_center_dummy}..."
			IFS=', ' read -r -a dummy_center <<< "$( grab_runs ${file_center_dummy} )"             # CENTER, Q2=0p5, W=2p40
			echo "Dummy Run Numbers: [${dummy_center[@]}]"
			echo
			echo "Reading in run numbers for center file ${file_center}..."
			IFS=', ' read -r -a data_center <<< "$( grab_runs ${file_center} )"		 # CENTER, Q2=0p5, W=2p40
			echo "Data Run Numbers: [${data_center[@]}]"
			echo
		    fi
		    LOEPS=0.4515
		    HIEPS=0.6979
		    KIN="Q0p5W2p40_${EPSILON}e"
		fi

		if [[ $Q2 = "0p4" && $W = "2p20" ]]; then
		    if [[ $i = "RIGHT" ]]; then
			file_right_dummy="Q0p4W2p20right_${EPSILON}e_dummy"
			file_right="Q0p4W2p20right_${EPSILON}e"
			echo "Reading in run numbers for right file ${file_right_dummy}..."
			IFS=', ' read -r -a dummy_right <<< "$( grab_runs ${file_right_dummy} )"             # RIGHT, Q2=0p4, W=2p20
			echo "Dummy Run Numbers: [${dummy_right[@]}]"
			echo
			echo "Reading in run numbers for right file ${file_right}..."
			IFS=', ' read -r -a data_right <<< "$( grab_runs ${file_right} )"		 # RIGHT, Q2=0p4, W=2p20
			echo "Data Run Numbers: [${data_right[@]}]"
			echo
		    elif [[ $i = "LEFT" ]]; then
			file_left_dummy="Q0p4W2p20left_${EPSILON}e_dummy"
			file_left="Q0p4W2p20left_${EPSILON}e"
			echo "Reading in run numbers for left file ${file_left_dummy}..."
			IFS=', ' read -r -a dummy_left <<< "$( grab_runs ${file_left_dummy} )"             # LEFT, Q2=0p4, W=2p20
			echo "Dummy Run Numbers: [${dummy_left[@]}]"
			echo
			echo "Reading in run numbers for left file ${file_left}..."
			IFS=', ' read -r -a data_left <<< "$( grab_runs ${file_left} )"		 # LEFT, Q2=0p4, W=2p20
			echo "Data Run Numbers: [${data_left[@]}]"
			echo
		    elif [[ $i = "CENTER" ]]; then
			file_center_dummy="Q0p4W2p20center_${EPSILON}e_dummy"
			file_center="Q0p4W2p20center_${EPSILON}e"
			echo "Reading in run numbers for center file ${file_center_dummy}..."
			IFS=', ' read -r -a dummy_center <<< "$( grab_runs ${file_center_dummy} )"             # CENTER, Q2=0p4, W=2p20
			echo "Dummy Run Numbers: [${dummy_center[@]}]"
			echo
			echo "Reading in run numbers for center file ${file_center}..."
			IFS=', ' read -r -a data_center <<< "$( grab_runs ${file_center} )"		 # CENTER, Q2=0p4, W=2p20
			echo "Data Run Numbers: [${data_center[@]}]"
			echo
		    fi
		    LOEPS=0.2860
		    HIEPS=0.7810
		    KIN="Q0p4W2p20_${EPSILON}e"
		fi		
		##############
		##############
		##############
	    done

	    # Define input and output file names
	    OutDATAFilename="Analysed_Data_${KIN}"
	    OutDUMMYFilename="Analysed_Dummy_${KIN}"
	    OutFullAnalysisFilename="FullAnalysis_${KIN}"

	    if [ $j = "low" ]; then
		cd "${LTANAPATH}/src/setup"
		echo
		echo "Redefining model cross-section model definitions..."
		echo
		python3 set_sig_fortran.py ${Q2} ${W} ${ParticleType} ${POL}			
		echo
		echo "Finding new simc weight for low epsilon..."
	    else
		echo
		echo "Finding new simc weight for for high epsilon..."
	    fi

	    cd "${LTANAPATH}/src"	    
		    python3 main_iter.py ${KIN} ${W} ${Q2} ${LOEPS} ${HIEPS} ${ParticleType} $j ${POL} ${OutFullAnalysisFilename} ${formatted_date} ${ANALYSIS_CONFIG_SENTINEL} ${ANALYSIS_CONFIG_SENTINEL} ${DEBUG}

	    # Check the exit status of the Python script
	    if [ $? -ne 0 ]; then
		echo
		echo
		echo "1 ERROR: Python script failed!"
		echo "       See error above..."
		exit 1
	    fi	

	    if [ $j = "low" ]; then
		echo
		echo
		echo
		echo "Low Epsilon Completed!"
	    else
		echo
		echo
		echo
		echo "High Epsilon Completed!"	
	    fi	    
	done
    done
elif [[ $i_flag != "true" && $a_flag = "true" ]]; then
    # Run for N iterations
    for ((iter=1; iter<=50; iter++)); do
	echo
	echo "============================================================="
	echo "Running automated iteration algorithm [iteration ${iter}/50]"
	echo "============================================================="
	echo

	# Find new date for each iteration
	# - `date` is a command that prints or sets the system date and time.
	# - `+%H` extracts the hour in 24-hour format.
	# - `+%M` extracts the minute.
	# - `+%S` extracts the second.
	# - `+%Y` extracts the year.
	# - `+%B` extracts the full month name.
	# - `%d` extracts the day of the month.
	formatted_date=$(date +%Y%B%d_H%HM%MS%S)
	
	# Need to rerun loop separately so that the combined files for high and low epsilon exists for diamond cut script
	declare -a EPS=("low" "high")
	for j in "${EPS[@]}"
	do

	    # Redefine epsilon based on loop
	    EPSILON=$j

	    # Function that calls python script to grab run numbers
	    grab_runs () {
		RunList=$1
		# Location of list of run lists
		INPDIR="${UTILPATH}/run_list/${ANATYPE}LT/${RunList}"
		if [[ -e $INPDIR ]]; then
		    cd "${LTANAPATH}/src/setup"
		    RunNumArr=$(python3 getRunNumbers.py $INPDIR)
		    echo $RunNumArr
		else
		    exit
		fi
	    }

	    echo
	    echo "---------------------------------------------------------"
	    echo
	    echo "${formatted_date}"
	    echo
	    echo "Running weight iteration analysis for Q2=${Q2}, W=${W}, ${EPSILON} setting..."
	    echo
	    echo "                       Iteration: ${iter} (maximum 50)"
	    echo "                       Binning/ranges: resolved by background_config.py"
	    echo
	    echo "---------------------------------------------------------"
	    echo

	    data_right=()
	    data_left=()
	    data_center=()
	    dummy_right=()
	    dummy_left=()
	    dummy_center=()
	    # Get run numbers for left, right, and, center settings
	    declare -a PHI=("RIGHT" "LEFT" "CENTER")
	    for i in "${PHI[@]}"
	    do
		##############
		# HARD CODED #
		##############
		if [[ $Q2 = "5p5" && $W = "3p02" ]]; then
		    if [[ $i = "RIGHT" ]]; then
			# Define run list based off kinematics selected
			file_right_dummy="Q5p5W3p02right_${EPSILON}e_dummy"
			file_right="Q5p5W3p02right_${EPSILON}e"
			echo "Reading in run numbers for right file ${file_right_dummy}..."
			# Converts python output to bash array
			IFS=', ' read -r -a dummy_right <<< "$( grab_runs ${file_right_dummy} )"             # RIGHT, Q2=5p5, W=3p02
			echo "Dummy Run Numbers: [${dummy_right[@]}]"
			echo
			echo "Reading in run numbers for right file ${file_right}..."
			IFS=', ' read -r -a data_right <<< "$( grab_runs ${file_right} )"             # RIGHT, Q2=5p5, W=3p02
			echo "Data Run Numbers: [${data_right[@]}]"
			echo
		    elif [[ $i = "LEFT" ]]; then
			file_left_dummy="Q5p5W3p02left_${EPSILON}e_dummy"
			file_left="Q5p5W3p02left_${EPSILON}e"
			echo "Reading in run numbers for left file ${file_left_dummy}..."
			IFS=', ' read -r -a dummy_left <<< "$( grab_runs ${file_left_dummy} )"             # LEFT, Q2=5p5, W=3p02
			echo "Dummy Run Numbers: [${dummy_left[@]}]"
			echo
			echo "Reading in run numbers for left file ${file_left}..."
			IFS=', ' read -r -a data_left <<< "$( grab_runs ${file_left} )"		 # LEFT, Q2=5p5, W=3p02
			echo "Data Run Numbers: [${data_left[@]}]"
			echo
		    elif [[ $i = "CENTER" ]]; then
			file_center_dummy="Q5p5W3p02center_${EPSILON}e_dummy"
			file_center="Q5p5W3p02center_${EPSILON}e"
			echo "Reading in run numbers for center file ${file_center_dummy}..."
			IFS=', ' read -r -a dummy_center <<< "$( grab_runs ${file_center_dummy} )"             # CENTER, Q2=5p5, W=3p02
			echo "Dummy Run Numbers: [${dummy_center[@]}]"
			echo
			echo "Reading in run numbers for center file ${file_center}..."
			IFS=', ' read -r -a data_center <<< "$( grab_runs ${file_center} )"		 # CENTER, Q2=5p5, W=3p02
			echo "Data Run Numbers: [${data_center[@]}]"
			echo
		    fi
		    LOEPS=0.1838
		    HIEPS=0.5291
		    KIN="Q5p5W3p02_${EPSILON}e"
		fi

		if [[ $Q2 = "4p4" && $W = "2p74" ]]; then
		    if [[ $i = "RIGHT" ]]; then
			file_right_dummy="Q4p4W2p74right_${EPSILON}e_dummy"
			file_right="Q4p4W2p74right_${EPSILON}e"
			echo "Reading in run numbers for right file ${file_right_dummy}..."
			IFS=', ' read -r -a dummy_right <<< "$( grab_runs ${file_right_dummy} )"             # RIGHT, Q2=4p4, W=2p74
			echo "Dummy Run Numbers: [${dummy_right[@]}]"
			echo
			echo "Reading in run numbers for right file ${file_right}..."
			IFS=', ' read -r -a data_right <<< "$( grab_runs ${file_right} )"		 # RIGHT, Q2=4p4, W=2p74
			echo "Data Run Numbers: [${data_right[@]}]"
			echo
		    elif [[ $i = "LEFT" ]]; then
			file_left_dummy="Q4p4W2p74left_${EPSILON}e_dummy"
			file_left="Q4p4W2p74left_${EPSILON}e"
			echo "Reading in run numbers for left file ${file_left_dummy}..."
			IFS=', ' read -r -a dummy_left <<< "$( grab_runs ${file_left_dummy} )"             # LEFT, Q2=4p4, W=2p74
			echo "Dummy Run Numbers: [${dummy_left[@]}]"
			echo
			echo "Reading in run numbers for left file ${file_left}..."
			IFS=', ' read -r -a data_left <<< "$( grab_runs ${file_left} )"		 # LEFT, Q2=4p4, W=2p74
			echo "Data Run Numbers: [${data_left[@]}]"
			echo
		    elif [[ $i = "CENTER" ]]; then
			file_center_dummy="Q4p4W2p74center_${EPSILON}e_dummy"
			file_center="Q4p4W2p74center_${EPSILON}e"
			echo "Reading in run numbers for center file ${file_center_dummy}..."
			IFS=', ' read -r -a dummy_center <<< "$( grab_runs ${file_center_dummy} )"             # CENTER, Q2=4p4, W=2p74
			echo "Dummy Run Numbers: [${dummy_center[@]}]"
			echo
			echo "Reading in run numbers for center file ${file_center}..."
			IFS=', ' read -r -a data_center <<< "$( grab_runs ${file_center} )"		 # CENTER, Q2=4p4, W=2p74
			echo "Data Run Numbers: [${data_center[@]}]"
			echo
		    fi
		    LOEPS=0.4805
		    HIEPS=0.7148
		    KIN="Q4p4W2p74_${EPSILON}e"
		fi

		if [[ $Q2 = "3p0" && $W = "3p14" ]]; then
		    if [[ $i = "RIGHT" ]]; then
			file_right_dummy="Q3p0W3p14right_${EPSILON}e_dummy"
			file_right="Q3p0W3p14right_${EPSILON}e"
			echo "Reading in run numbers for right file ${file_right_dummy}..."
			IFS=', ' read -r -a dummy_right <<< "$( grab_runs ${file_right_dummy} )"             # RIGHT, Q2=3p0, W=3p14
			echo "Dummy Run Numbers: [${dummy_right[@]}]"
			echo
			echo "Reading in run numbers for right file ${file_right}..."
			IFS=', ' read -r -a data_right <<< "$( grab_runs ${file_right} )"		 # RIGHT, Q2=3p0, W=3p14
			echo "Data Run Numbers: [${data_right[@]}]"
			echo
		    elif [[ $i = "LEFT" ]]; then
			file_left_dummy="Q3p0W3p14left_${EPSILON}e_dummy"
			file_left="Q3p0W3p14left_${EPSILON}e"
			echo "Reading in run numbers for left file ${file_left_dummy}..."
			IFS=', ' read -r -a dummy_left <<< "$( grab_runs ${file_left_dummy} )"             # LEFT, Q2=3p0, W=3p14
			echo "Dummy Run Numbers: [${dummy_left[@]}]"
			echo
			echo "Reading in run numbers for left file ${file_left}..."
			IFS=', ' read -r -a data_left <<< "$( grab_runs ${file_left} )"		 # LEFT, Q2=3p0, W=3p14
			echo "Data Run Numbers: [${data_left[@]}]"
			echo
		    elif [[ $i = "CENTER" ]]; then
			file_center_dummy="Q3p0W3p14center_${EPSILON}e_dummy"
			file_center="Q3p0W3p14center_${EPSILON}e"
			echo "Reading in run numbers for center file ${file_center_dummy}..."
			IFS=', ' read -r -a dummy_center <<< "$( grab_runs ${file_center_dummy} )"             # CENTER, Q2=3p0, W=3p14
			echo "Dummy Run Numbers: [${dummy_center[@]}]"
			echo
			echo "Reading in run numbers for center file ${file_center}..."
			IFS=', ' read -r -a data_center <<< "$( grab_runs ${file_center} )"		 # CENTER, Q2=3p0, W=3p14
			echo "Data Run Numbers: [${data_center[@]}]"
			echo
		    fi
		    LOEPS=0.3935
		    HIEPS=0.6668
		    KIN="Q3p0W3p14_${EPSILON}e"
		fi

		if [[ $Q2 = "3p0" && $W = "2p32" ]]; then
		    if [[ $i = "RIGHT" ]]; then
			file_right_dummy="Q3p0W2p32right_${EPSILON}e_dummy"
			file_right="Q3p0W2p32right_${EPSILON}e"
			echo "Reading in run numbers for right file ${file_right_dummy}..."
			IFS=', ' read -r -a dummy_right <<< "$( grab_runs ${file_right_dummy} )"             # RIGHT, Q2=3p0, W=2p32
			echo "Dummy Run Numbers: [${dummy_right[@]}]"
			echo
			echo "Reading in run numbers for right file ${file_right}..."
			IFS=', ' read -r -a data_right <<< "$( grab_runs ${file_right} )"		 # RIGHT, Q2=3p0, W=2p32
			echo "Data Run Numbers: [${data_right[@]}]"
			echo
		    elif [[ $i = "LEFT" ]]; then
			file_left_dummy="Q3p0W2p32left_${EPSILON}e_dummy"
			file_left="Q3p0W2p32left_${EPSILON}e"
			echo "Reading in run numbers for left file ${file_left_dummy}..."
			IFS=', ' read -r -a dummy_left <<< "$( grab_runs ${file_left_dummy} )"             # LEFT, Q2=3p0, W=2p32
			echo "Dummy Run Numbers: [${dummy_left[@]}]"
			echo
			echo "Reading in run numbers for left file ${file_left}..."
			IFS=', ' read -r -a data_left <<< "$( grab_runs ${file_left} )"		 # LEFT, Q2=3p0, W=2p32
			echo "Data Run Numbers: [${data_left[@]}]"
			echo
		    elif [[ $i = "CENTER" ]]; then
			file_center_dummy="Q3p0W2p32center_${EPSILON}e_dummy"
			file_center="Q3p0W2p32center_${EPSILON}e"
			echo "Reading in run numbers for center file ${file_center_dummy}..."
			IFS=', ' read -r -a dummy_center <<< "$( grab_runs ${file_center_dummy} )"             # CENTER, Q2=3p0, W=2p32
			echo "Dummy Run Numbers: [${dummy_center[@]}]"
			echo
			echo "Reading in run numbers for center file ${file_center}..."
			IFS=', ' read -r -a data_center <<< "$( grab_runs ${file_center} )"		 # CENTER, Q2=3p0, W=2p32
			echo "Data Run Numbers: [${data_center[@]}]"
			echo
		    fi
		    LOEPS=0.5736
		    HIEPS=0.8791
		    KIN="Q3p0W2p32_${EPSILON}e"
		fi

		if [[ $Q2 = "2p1" && $W = "2p95" ]]; then
		    if [[ $i = "RIGHT" ]]; then
			file_right_dummy="Q2p1W2p95right_${EPSILON}e_dummy"
			file_right="Q2p1W2p95right_${EPSILON}e"
			echo "Reading in run numbers for right file ${file_right_dummy}..."
			IFS=', ' read -r -a dummy_right <<< "$( grab_runs ${file_right_dummy} )"             # RIGHT, Q2=2p1, W=2p95
			echo "Dummy Run Numbers: [${dummy_right[@]}]"
			echo
			echo "Reading in run numbers for right file ${file_right}..."
			IFS=', ' read -r -a data_right <<< "$( grab_runs ${file_right} )"		 # RIGHT, Q2=2p1, W=2p95
			echo "Data Run Numbers: [${data_right[@]}]"
			echo
		    elif [[ $i = "LEFT" ]]; then
			file_left_dummy="Q2p1W2p95left_${EPSILON}e_dummy"
			file_left="Q2p1W2p95left_${EPSILON}e"
			echo "Reading in run numbers for left file ${file_left_dummy}..."
			IFS=', ' read -r -a dummy_left <<< "$( grab_runs ${file_left_dummy} )"             # LEFT, Q2=2p1, W=2p95
			echo "Dummy Run Numbers: [${dummy_left[@]}]"
			echo
			echo "Reading in run numbers for left file ${file_left}..."
			IFS=', ' read -r -a data_left <<< "$( grab_runs ${file_left} )"		 # LEFT, Q2=2p1, W=2p95
			echo "Data Run Numbers: [${data_left[@]}]"
			echo
		    elif [[ $i = "CENTER" ]]; then
			file_center_dummy="Q2p1W2p95center_${EPSILON}e_dummy"
			file_center="Q2p1W2p95center_${EPSILON}e"
			echo "Reading in run numbers for center file ${file_center_dummy}..."
			IFS=', ' read -r -a dummy_center <<< "$( grab_runs ${file_center_dummy} )"             # CENTER, Q2=2p1, W=2p95
			echo "Dummy Run Numbers: [${dummy_center[@]}]"
			echo
			echo "Reading in run numbers for center file ${file_center}..."
			IFS=', ' read -r -a data_center <<< "$( grab_runs ${file_center} )"		 # CENTER, Q2=2p1, W=2p95
			echo "Data Run Numbers: [${data_center[@]}]"
			echo
		    fi
		    LOEPS=0.2477
		    HIEPS=0.7864
		    KIN="Q2p1W2p95_${EPSILON}e"
		fi

		if [[ $Q2 = "0p5" && $W = "2p40" ]]; then
		    if [[ $i = "RIGHT" ]]; then
			file_right_dummy="Q0p5W2p40right_${EPSILON}e_dummy"
			file_right="Q0p5W2p40right_${EPSILON}e"
			echo "Reading in run numbers for right file ${file_right_dummy}..."
			IFS=', ' read -r -a dummy_right <<< "$( grab_runs ${file_right_dummy} )"             # RIGHT, Q2=0p5, W=2p40
			echo "Dummy Run Numbers: [${dummy_right[@]}]"
			echo
			echo "Reading in run numbers for right file ${file_right}..."
			IFS=', ' read -r -a data_right <<< "$( grab_runs ${file_right} )"		 # RIGHT, Q2=0p5, W=2p40
			echo "Data Run Numbers: [${data_right[@]}]"
			echo
		    elif [[ $i = "LEFT" ]]; then
			file_left_dummy="Q0p5W2p40left_${EPSILON}e_dummy"
			file_left="Q0p5W2p40left_${EPSILON}e"
			echo "Reading in run numbers for left file ${file_left_dummy}..."
			IFS=', ' read -r -a dummy_left <<< "$( grab_runs ${file_left_dummy} )"             # LEFT, Q2=0p5, W=2p40
			echo "Dummy Run Numbers: [${dummy_left[@]}]"
			echo
			echo "Reading in run numbers for left file ${file_left}..."
			IFS=', ' read -r -a data_left <<< "$( grab_runs ${file_left} )"		 # LEFT, Q2=0p5, W=2p40
			echo "Data Run Numbers: [${data_left[@]}]"
			echo
		    elif [[ $i = "CENTER" ]]; then
			file_center_dummy="Q0p5W2p40center_${EPSILON}e_dummy"
			file_center="Q0p5W2p40center_${EPSILON}e"
			echo "Reading in run numbers for center file ${file_center_dummy}..."
			IFS=', ' read -r -a dummy_center <<< "$( grab_runs ${file_center_dummy} )"             # CENTER, Q2=0p5, W=2p40
			echo "Dummy Run Numbers: [${dummy_center[@]}]"
			echo
			echo "Reading in run numbers for center file ${file_center}..."
			IFS=', ' read -r -a data_center <<< "$( grab_runs ${file_center} )"		 # CENTER, Q2=0p5, W=2p40
			echo "Data Run Numbers: [${data_center[@]}]"
			echo
		    fi
		    LOEPS=0.4515
		    HIEPS=0.6979
		    KIN="Q0p5W2p40_${EPSILON}e"
		fi

		if [[ $Q2 = "0p4" && $W = "2p20" ]]; then
		    if [[ $i = "RIGHT" ]]; then
			file_right_dummy="Q0p4W2p20right_${EPSILON}e_dummy"
			file_right="Q0p4W2p20right_${EPSILON}e"
			echo "Reading in run numbers for right file ${file_right_dummy}..."
			IFS=', ' read -r -a dummy_right <<< "$( grab_runs ${file_right_dummy} )"             # RIGHT, Q2=0p4, W=2p20
			echo "Dummy Run Numbers: [${dummy_right[@]}]"
			echo
			echo "Reading in run numbers for right file ${file_right}..."
			IFS=', ' read -r -a data_right <<< "$( grab_runs ${file_right} )"		 # RIGHT, Q2=0p4, W=2p20
			echo "Data Run Numbers: [${data_right[@]}]"
			echo
		    elif [[ $i = "LEFT" ]]; then
			file_left_dummy="Q0p4W2p20left_${EPSILON}e_dummy"
			file_left="Q0p4W2p20left_${EPSILON}e"
			echo "Reading in run numbers for left file ${file_left_dummy}..."
			IFS=', ' read -r -a dummy_left <<< "$( grab_runs ${file_left_dummy} )"             # LEFT, Q2=0p4, W=2p20
			echo "Dummy Run Numbers: [${dummy_left[@]}]"
			echo
			echo "Reading in run numbers for left file ${file_left}..."
			IFS=', ' read -r -a data_left <<< "$( grab_runs ${file_left} )"		 # LEFT, Q2=0p4, W=2p20
			echo "Data Run Numbers: [${data_left[@]}]"
			echo
		    elif [[ $i = "CENTER" ]]; then
			file_center_dummy="Q0p4W2p20center_${EPSILON}e_dummy"
			file_center="Q0p4W2p20center_${EPSILON}e"
			echo "Reading in run numbers for center file ${file_center_dummy}..."
			IFS=', ' read -r -a dummy_center <<< "$( grab_runs ${file_center_dummy} )"             # CENTER, Q2=0p4, W=2p20
			echo "Dummy Run Numbers: [${dummy_center[@]}]"
			echo
			echo "Reading in run numbers for center file ${file_center}..."
			IFS=', ' read -r -a data_center <<< "$( grab_runs ${file_center} )"		 # CENTER, Q2=0p4, W=2p20
			echo "Data Run Numbers: [${data_center[@]}]"
			echo
		    fi
		    LOEPS=0.2860
		    HIEPS=0.7810
		    KIN="Q0p4W2p20_${EPSILON}e"
		fi		
		##############
		##############
		##############
	    done

	    # Define input and output file names
	    OutDATAFilename="Analysed_Data_${KIN}"
	    OutDUMMYFilename="Analysed_Dummy_${KIN}"
	    OutFullAnalysisFilename="FullAnalysis_${KIN}"

	    if [ $j = "low" ]; then
		cd "${LTANAPATH}/src/setup"
		echo
		echo "Redefining model cross-section model definitions..."
		echo
		python3 set_sig_fortran.py ${Q2} ${W} ${ParticleType} ${POL}			
		echo
		echo "Finding new simc weight for low epsilon..."
		    else
			echo
			echo "Finding new simc weight for for high epsilon..."
		    fi

		    export_background_sample_paths "${Q2}" "${W}" "${EPSILON}"

		    cd "${LTANAPATH}/src"
		    python3 main_auto.py ${KIN} ${W} ${Q2} ${LOEPS} ${HIEPS} ${ParticleType} $j ${POL} ${OutFullAnalysisFilename} ${formatted_date} ${ANALYSIS_CONFIG_SENTINEL} ${ANALYSIS_CONFIG_SENTINEL} ${DEBUG} ${ANALYSIS_CONFIG_SENTINEL}

	    # Check the exit status of the Python script
	    if [ $? -ne 0 ]; then
		echo
		echo
		echo "1 ERROR: Python script failed!"
		echo "       See error above..."
		exit 1
	    fi	

	    if [ $j = "low" ]; then
		echo
		echo
		echo
		echo "Low Epsilon Completed!"
	    else
		echo
		echo
		echo
		echo "High Epsilon Completed!"	
	    fi	    
	done
    done
else
	echo
	echo "ERROR: Invalid combination of flags!"
	echo "       Please use either -i or -a flag."
	echo
	exit 1
fi
    
echo
echo
echo
echo "Script Complete!"
