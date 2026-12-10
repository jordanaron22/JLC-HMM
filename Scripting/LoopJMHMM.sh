#!/bin/bash -l

declare -A ResourceLimit

array_start=126
array_end=250


# key: simulation_days|num_people|fit_mix_num|model_type|emission_overlap
# emission_overlap: low, mid (medium), or high
# value: recommended_time_hours memory_limit_gb
ResourceLimit["1|5000|5|joint|low"]="9 7"
ResourceLimit["3|5000|5|joint|low"]="6 8"
ResourceLimit["7|5000|5|joint|low"]="6 10"

ResourceLimit["1|5000|5|joint|mid"]="21 7"
ResourceLimit["3|5000|5|joint|mid"]="10 8"
ResourceLimit["7|5000|5|joint|mid"]="10 10"

ResourceLimit["1|5000|5|joint|high"]="34 7"
ResourceLimit["3|5000|5|joint|high"]="48 8"
ResourceLimit["7|5000|5|joint|high"]="15 10"

ResourceLimit["1|5000|5|two_stage|low"]="23 7"
ResourceLimit["3|5000|5|two_stage|low"]="6 8"
ResourceLimit["7|5000|5|two_stage|low"]="6 10"

ResourceLimit["1|5000|5|two_stage|mid"]="35 7"
ResourceLimit["3|5000|5|two_stage|mid"]="10 8"
ResourceLimit["7|5000|5|two_stage|mid"]="10 10"

ResourceLimit["1|5000|5|two_stage|high"]="51 7"
ResourceLimit["3|5000|5|two_stage|high"]="24 8"
ResourceLimit["7|5000|5|two_stage|high"]="16 10"

ResourceLimit["1|5000|1|joint|low"]="3 6"
ResourceLimit["3|5000|1|joint|low"]="4 6"
ResourceLimit["7|5000|1|joint|low"]="5 7"

ResourceLimit["1|5000|2|joint|low"]="3 6"
ResourceLimit["3|5000|2|joint|low"]="4 6"
ResourceLimit["7|5000|2|joint|low"]="5 7"

ResourceLimit["1|5000|3|joint|low"]="5 6"
ResourceLimit["3|5000|3|joint|low"]="6 6"
ResourceLimit["7|5000|3|joint|low"]="9 9"

ResourceLimit["1|5000|4|joint|low"]="5 6"
ResourceLimit["3|5000|4|joint|low"]="6 6"
ResourceLimit["7|5000|4|joint|low"]="7 8"

ResourceLimit["1|5000|6|joint|low"]="12 7"
ResourceLimit["3|5000|6|joint|low"]="12 10"
ResourceLimit["7|5000|6|joint|low"]="12 11"

ResourceLimit["1|5000|7|joint|low"]="14 8"
ResourceLimit["3|5000|7|joint|low"]="14 8"
ResourceLimit["7|5000|7|joint|low"]="14 13"


# Joint class-count sweep at medium and high emission overlap.
# Start with the existing first-pass allowances. For longer fits, also scale
# the observed low-overlap maximum by the five-class 95th-percentile runtime
# ratio for the same duration and overlap. Cap that extrapolation at 3x.
# Memory adds 1 GB to the matching low-overlap limit.
ResourceLimit["1|5000|1|joint|mid"]="5 7"
ResourceLimit["1|5000|2|joint|mid"]="6 7"
ResourceLimit["1|5000|3|joint|mid"]="7 7"
ResourceLimit["1|5000|4|joint|mid"]="7 7"
ResourceLimit["1|5000|6|joint|mid"]="18 8"
ResourceLimit["1|5000|7|joint|mid"]="23 9"

ResourceLimit["3|5000|1|joint|mid"]="7 7"
ResourceLimit["3|5000|2|joint|mid"]="6 7"
ResourceLimit["3|5000|3|joint|mid"]="6 7"
ResourceLimit["3|5000|4|joint|mid"]="7 7"
ResourceLimit["3|5000|6|joint|mid"]="18 11"
ResourceLimit["3|5000|7|joint|mid"]="24 9"

ResourceLimit["7|5000|1|joint|mid"]="5 8"
ResourceLimit["7|5000|2|joint|mid"]="6 8"
ResourceLimit["7|5000|3|joint|mid"]="9 10"
ResourceLimit["7|5000|4|joint|mid"]="8 9"
ResourceLimit["7|5000|6|joint|mid"]="18 12"
ResourceLimit["7|5000|7|joint|mid"]="24 14"

ResourceLimit["1|5000|1|joint|high"]="6 7"
ResourceLimit["1|5000|2|joint|high"]="6 7"
ResourceLimit["1|5000|3|joint|high"]="8 7"
ResourceLimit["1|5000|4|joint|high"]="9 7"
ResourceLimit["1|5000|6|joint|high"]="23 8"
ResourceLimit["1|5000|7|joint|high"]="30 9"

ResourceLimit["3|5000|1|joint|high"]="12 7"
ResourceLimit["3|5000|2|joint|high"]="10 7"
ResourceLimit["3|5000|3|joint|high"]="14 7"
ResourceLimit["3|5000|4|joint|high"]="17 7"
ResourceLimit["3|5000|6|joint|high"]="29 11"
ResourceLimit["3|5000|7|joint|high"]="39 9"

ResourceLimit["7|5000|1|joint|high"]="7 8"
ResourceLimit["7|5000|2|joint|high"]="9 8"
ResourceLimit["7|5000|3|joint|high"]="11 10"
ResourceLimit["7|5000|4|joint|high"]="16 9"
ResourceLimit["7|5000|6|joint|high"]="25 12"
ResourceLimit["7|5000|7|joint|high"]="30 14"

ScenarioKeys=(
    # "1|5000|5|joint|low"
    # "3|5000|5|joint|low"
    # "7|5000|5|joint|low"

    # "1|5000|5|joint|mid"
    # "3|5000|5|joint|mid"
    # "7|5000|5|joint|mid"

    # "1|5000|5|joint|high"
    # "3|5000|5|joint|high"
    # "7|5000|5|joint|high"

    # "1|5000|5|two_stage|low"
    # "3|5000|5|two_stage|low"
    # "7|5000|5|two_stage|low"

    # "1|5000|5|two_stage|mid"
    # "3|5000|5|two_stage|mid"
    # "7|5000|5|two_stage|mid"

    # "1|5000|5|two_stage|high"
    # "3|5000|5|two_stage|high"
    # "7|5000|5|two_stage|high"

    # "1|5000|1|joint|low"
    # "1|5000|2|joint|low"
    # "1|5000|3|joint|low"
    # "1|5000|4|joint|low"
    # "1|5000|6|joint|low"
    # "1|5000|7|joint|low"

    # "3|5000|1|joint|low"
    # "3|5000|2|joint|low"
    # "3|5000|3|joint|low"
    # "3|5000|4|joint|low"
    # "3|5000|6|joint|low"
    # "3|5000|7|joint|low"

    # "7|5000|1|joint|low"
    # "7|5000|2|joint|low"
    # "7|5000|3|joint|low"
    # "7|5000|4|joint|low"
    # "7|5000|6|joint|low"
    # "7|5000|7|joint|low"

    # Joint fits beyond the existing five-class runs at medium and high overlap.
    "1|5000|1|joint|mid"
    "1|5000|2|joint|mid"
    "1|5000|3|joint|mid"
    "1|5000|4|joint|mid"
    "1|5000|6|joint|mid"
    "1|5000|7|joint|mid"

    "3|5000|1|joint|mid"
    "3|5000|2|joint|mid"
    "3|5000|3|joint|mid"
    "3|5000|4|joint|mid"
    "3|5000|6|joint|mid"
    "3|5000|7|joint|mid"

    "7|5000|1|joint|mid"
    "7|5000|2|joint|mid"
    "7|5000|3|joint|mid"
    "7|5000|4|joint|mid"
    "7|5000|6|joint|mid"
    "7|5000|7|joint|mid"

    "1|5000|1|joint|high"
    "1|5000|2|joint|high"
    "1|5000|3|joint|high"
    "1|5000|4|joint|high"
    "1|5000|6|joint|high"
    "1|5000|7|joint|high"

    "3|5000|1|joint|high"
    "3|5000|2|joint|high"
    "3|5000|3|joint|high"
    "3|5000|4|joint|high"
    "3|5000|6|joint|high"
    "3|5000|7|joint|high"

    "7|5000|1|joint|high"
    "7|5000|2|joint|high"
    "7|5000|3|joint|high"
    "7|5000|4|joint|high"
    "7|5000|6|joint|high"
    "7|5000|7|joint|high"

)

manifest_file="expected_jobs.tsv"
run_id=$(date +"%Y%m%d_%H%M%S")

mkdir -p "$(dirname "$manifest_file")"

if [ ! -f "$manifest_file" ]; then
    printf "run_id\tslurm_job_id\tjob_name\tsim_num\texpected_file\tfit_mix_num\tmodel_type\tdata_source\trun_bootstrap\tinit_jitter_scale\trun_leave_one_out_cv\tuse_hot_start\tsimulation_days\tnum_people\ttrue_mix_num\tsave_reduced_output\tclass_selection_run\temission_overlap\trequested_time\trequested_mem\n" > "$manifest_file"
fi

true_mix_num=5
save_reduced_output=true
class_selection_run=true
use_hot_start=false
init_jitter_scale=0.1
data_source="simulation"
run_bootstrap=false
run_leave_one_out_cv=false

for scenario_key in "${ScenarioKeys[@]}"; do
    IFS='|' read -r simulation_days num_people fit_mix_num model_type emission_overlap <<< "$scenario_key"

    if [ -z "${ResourceLimit[$scenario_key]+x}" ]; then
        echo "Missing resource limit for scenario: $scenario_key" >&2
        exit 1
    fi

    read -r requested_time requested_mem <<< "${ResourceLimit[$scenario_key]}"

    job_name="JLC_d${simulation_days}_n${num_people}_true${true_mix_num}_fit${fit_mix_num}_${model_type}_${emission_overlap}"

    case "$emission_overlap" in
        low)
            overlap_label="Low"
            ;;
        mid)
            overlap_label="Mid"
            ;;
        high)
            overlap_label="High"
            ;;
        *)
            echo "Unknown emission_overlap: $emission_overlap" >&2
            exit 1
            ;;
    esac

    expected_file_prefix="JMHMMDays${simulation_days}People${num_people}Overlap${overlap_label}"

    if [ "$model_type" = "two_stage" ]; then
        expected_file_prefix="${expected_file_prefix}NoSurv"
    fi

    if [ "$run_bootstrap" = "true" ]; then
        expected_file_prefix="${expected_file_prefix}Bootstrap"
    fi

    if [ "$run_leave_one_out_cv" = "true" ]; then
        expected_file_prefix="${expected_file_prefix}LeaveOut"
    fi

    if [ "$init_jitter_scale" != "0" ] && [ "$init_jitter_scale" != "0.0" ]; then
        expected_file_prefix="${expected_file_prefix}RandInit"
    fi

    if [ "$use_hot_start" = "true" ]; then
        expected_file_prefix="${expected_file_prefix}LoadIn"
    fi

    if [ "$class_selection_run" = "true" ]; then
        expected_file_prefix="${expected_file_prefix}ClassSelection"
    fi

    if [ "$save_reduced_output" = "true" ]; then
        expected_file_prefix="${expected_file_prefix}Reduced"
    fi

    submitted_job_id=$(sbatch --parsable --array="${array_start}-${array_end}" --job-name="$job_name" --time="${requested_time}":00:00 --mem="${requested_mem}"gb SubLoopJMHMM.sh $fit_mix_num $model_type $data_source $run_bootstrap $init_jitter_scale $run_leave_one_out_cv $use_hot_start $simulation_days $num_people $true_mix_num $save_reduced_output $class_selection_run $emission_overlap $requested_time $requested_mem)

    for sim_num in $(seq "$array_start" "$array_end"); do
        expected_file="Routputs/${expected_file_prefix}TrueMix${true_mix_num}FitMix${fit_mix_num}Seed${sim_num}len96.rda"
        printf "%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n" "$run_id" "$submitted_job_id" "$job_name" "$sim_num" "$expected_file" "$fit_mix_num" "$model_type" "$data_source" "$run_bootstrap" "$init_jitter_scale" "$run_leave_one_out_cv" "$use_hot_start" "$simulation_days" "$num_people" "$true_mix_num" "$save_reduced_output" "$class_selection_run" "$emission_overlap" "$requested_time" "$requested_mem" >> "$manifest_file"
    done
done
