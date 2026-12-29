# Feed the real executable one line per prompt, including blank answers.
# A separate working directory exercises mesh lookup when launched from an IDE.
set(work "${CMAKE_CURRENT_BINARY_DIR}/interactive-test")
file(MAKE_DIRECTORY "${work}")
foreach(prefix field "cube test" "cube test_1")
    file(REMOVE "${work}/${prefix}.csv" "${work}/${prefix}.bmp")
endforeach()

function(run_session answers)
    file(WRITE "${work}/answers.txt" "${answers}")
    execute_process(COMMAND "${SOLVER}"
        WORKING_DIRECTORY "${work}" INPUT_FILE "${work}/answers.txt"
        RESULT_VARIABLE status OUTPUT_VARIABLE output ERROR_VARIABLE errors TIMEOUT 30)
    if(NOT status STREQUAL "0" OR output MATCHES "Could not complete")
        message(FATAL_ERROR "Interactive session failed (${status})\n${output}\n${errors}")
    endif()
    if(output MATCHES "MiniFB" OR errors MATCHES "MiniFB")
        message(FATAL_ERROR "Redirected input should skip the preview\n${output}\n${errors}")
    endif()
    set(transcript "${output}" PARENT_SCOPE)
endfunction()

# Neither cancelling a prompt nor closing stdin should kick off an automatic run.
run_session("\nq\n")
run_session("\n\n")
if(EXISTS "${work}/field.csv" OR EXISTS "${work}/field.bmp")
    message(FATAL_ERROR "Cancelled setup produced output")
endif()

string(REPEAT "\n" 9 defaults)
run_session("${defaults}\n\n")
if(NOT transcript MATCHES "RMSE .*mean absolute error .*max absolute error" OR NOT transcript MATCHES "No files saved"
   OR transcript MATCHES "Output prefix" OR EXISTS "${work}/field.csv" OR EXISTS "${work}/field.bmp")
    message(FATAL_ERROR "Default run must solve without saving\n${transcript}")
endif()

# Saving needs an explicit yes. A second run defaults back to no.
run_session("${defaults}y\n\ny\n${defaults}\n\n")
if(NOT transcript MATCHES "CPU WoP .*32 walks per probe .*seed 1"
   OR NOT transcript MATCHES "No files saved" OR transcript MATCHES "Output already exists"
   OR NOT EXISTS "${work}/field.csv" OR NOT EXISTS "${work}/field.bmp")
    message(FATAL_ERROR "Opt-in export failed\n${transcript}")
endif()

# Choose Cube, WoS and Poisson. Retry invalid size, X, walk count,
# epsilon, seed and thread count, then reuse the settings for a constant field.
string(CONCAT first
    "2\n2\n2\n"                       # Mesh, problem and method
    "0\n16\n9\n0.25\n"                # Image size and slice position
    "0\n4\nnan\n0.001\n-1\n42\n"      # Walks, tolerance and seed
    "0\n1\n"                           # Reject zero threads, then run serially
    "y\n\"cube test\"\n")
string(CONCAT second
    "y\n\n3\n\n\nm\n"                # Another solve, constant case at midpoint
    "\n\n\n\ny\n\n"                  # Reuse sampling and thread count, save with same prefix
    "\n\n\n")                        # Decline overwrite, accept new name and quit
run_session("${first}${second}")
if(NOT transcript MATCHES "CPU WoS .*4 walks per query .*seed 42 .*CPU threads 1"
   OR NOT transcript MATCHES "RMSE 0 [|] mean absolute error 0 [|] max absolute error 0"
   OR NOT transcript MATCHES "Output already exists" OR NOT transcript MATCHES "Field range \\[1, 1\\]")
    message(FATAL_ERROR "Settings, retry or repeat failed\n${transcript}")
endif()
file(STRINGS "${work}/cube test.csv" rows LIMIT_COUNT 2)
list(GET rows 1 sample)
if(NOT sample MATCHES "^[0-9]+,[0-9]+,0[.]25," OR NOT EXISTS "${work}/cube test_1.bmp")
    message(FATAL_ERROR "First result was overwritten or second output is missing")
endif()

# The constant cube fills the 16 x 16 frame. Its teal pixels must be BGR in the BMP.
file(READ "${work}/cube test_1.bmp" pixels OFFSET 54 HEX)
string(REPEAT "98a415" 256 teal)
if(NOT pixels STREQUAL teal)
    message(FATAL_ERROR "Unexpected colors in the constant field image")
endif()

# Each new equation adds just its own coefficient prompt. Correct an invalid
# answer, then compare the menu result with a scripted run of the same case.
function(check_problem number name option invalid answer expected)
    file(REMOVE "${work}/${name}.csv" "${work}/${name}.bmp")
    run_session("2\n${number}\n1\n${invalid}\n${answer}\n12\n\n8\n\n\n1\ny\n${name}\n\n")
    execute_process(COMMAND "${SOLVER}" --mesh cube --case "${name}" "${option}" "${expected}"
        --size 12 --walks 8 --out scripted WORKING_DIRECTORY "${work}" RESULT_VARIABLE status)
    if(NOT status STREQUAL "0" OR NOT EXISTS "${work}/${name}.bmp")
        message(FATAL_ERROR "Failed to run ${name}\n${transcript}")
    endif()
    execute_process(COMMAND "${CMAKE_COMMAND}" -E compare_files
        "${work}/${name}.csv" "${work}/scripted.csv" RESULT_VARIABLE different)
    if(different)
        message(FATAL_ERROR "Guided and scripted ${name} results differ\n${transcript}")
    endif()
endfunction()
check_problem(4 screened --absorption -1 "" 4)
check_problem(5 advection --drift nan -1.5 -1.5)
check_problem(6 anisotropic --diffusion 0 2.5 2.5)

# Exercise the original heat methods, retry invalid selections and verify that
# --method also works before --case. Compare the actual exported samples.
function(check_heat choice name unit columns)
    file(REMOVE "${work}/heat.csv" "${work}/heat.bmp")
    run_session("2\n7\n4\n${choice}\n0\n\n-1\n0.15\n1\n7\n4\n24\nm\n0\n16\n-1\n0.001\n-1\n42\n1\ny\nheat\n\n")
    if(NOT transcript MATCHES "CPU 3D heat ${name} .*7 frames .*16 walks per ${unit} .*seed 42 .*CPU threads 1"
       OR NOT transcript MATCHES "Final time 0.15" OR NOT transcript MATCHES "paths shared across frames"
       OR NOT transcript MATCHES "Method \\[2 WoS\\]" OR NOT EXISTS "${work}/heat.bmp")
        message(FATAL_ERROR "Heat setup or final export failed\n${transcript}")
    endif()
    file(STRINGS "${work}/heat.csv" header LIMIT_COUNT 1)
    if(NOT header MATCHES "${columns}$")
        message(FATAL_ERROR "Incorrect heat CSV columns for ${name}")
    endif()
    if(choice EQUAL 1 AND (NOT transcript MATCHES "Starts-only RMSE" OR NOT transcript MATCHES "reused exits"))
        message(FATAL_ERROR "Heat probe statistics missing\n${transcript}")
    endif()
    string(TOLOWER "${name}" method)
    execute_process(COMMAND "${SOLVER}" --method "${method}" --size 24 --mesh cube --case heat --duration 0.15
        --frames 7 --walks 16 --epsilon 0.001 --seed 42 --out scripted
        WORKING_DIRECTORY "${work}" RESULT_VARIABLE status)
    execute_process(COMMAND "${CMAKE_COMMAND}" -E compare_files
        "${work}/heat.csv" "${work}/scripted.csv" RESULT_VARIABLE different)
    if(NOT status STREQUAL "0" OR different)
        message(FATAL_ERROR "Guided and scripted heat results differ for ${name}")
    endif()
endfunction()
check_heat(1 WoP probe "estimate,error,starts_only,time")
check_heat(2 WoS query "estimate,error,time")

# Case 7 can also retain the interior spheres. Change the horizon and
# diffusivity and compare with a fresh scripted solve at different workers.
file(REMOVE "${work}/gaussian.csv" "${work}/gaussian.bmp")
string(CONCAT gaussian
    "2\n7\n3\n0.1\n0.2\n9\n16\n\n12\n\n43\n1\n\n"
    "y\n0.3\n0.37\n11\ny\ngaussian\n\n\n")
run_session("${gaussian}")
string(REGEX MATCHALL "Cache built in" gaussian_builds "${transcript}")
list(LENGTH gaussian_builds gaussian_count)
if(NOT gaussian_count EQUAL 1 OR NOT transcript MATCHES "CPU 3D heat ST-WoP .*11 frames .*12 walks per probe"
   OR NOT transcript MATCHES "Animation RMSE .* over 10 positive-time frames"
   OR NOT transcript MATCHES "Replaying cached exits" OR NOT transcript MATCHES "Starts-only RMSE"
   OR transcript MATCHES "Heating starts|du_dkappa" OR NOT EXISTS "${work}/gaussian.bmp")
    message(FATAL_ERROR "Gaussian ST-WoP replay failed\n${transcript}")
endif()
file(STRINGS "${work}/gaussian.csv" columns LIMIT_COUNT 1)
if(NOT columns MATCHES "exact,estimate,error,starts_only,time$")
    message(FATAL_ERROR "Unexpected Gaussian ST-WoP columns")
endif()
execute_process(COMMAND "${SOLVER}" --method stwop --size 16 --mesh cube --case heat
    --duration 0.37 --diffusivity 0.3 --frames 11 --walks 12 --seed 43 --out scripted
    WORKING_DIRECTORY "${work}" RESULT_VARIABLE status)
execute_process(COMMAND "${CMAKE_COMMAND}" -E compare_files
    "${work}/gaussian.csv" "${work}/scripted.csv" RESULT_VARIABLE different)
if(NOT status STREQUAL "0" OR different)
    message(FATAL_ERROR "Replayed Gaussian differs from a new solve\n${transcript}")
endif()

# Keep all Monte Carlo defaults and decline saving. Use a small image to
# keep the guided test fast even on Debug builds.
run_session("2\n7\n\n\n\n\n12\n\n\n\n\n\n\n\n")
if(NOT transcript MATCHES "CPU 3D heat WoS .*61 frames .*128 walks per query .*seed 1"
   OR NOT transcript MATCHES "No files saved")
    message(FATAL_ERROR "Heat defaults failed\n${transcript}")
endif()

execute_process(COMMAND "${SOLVER}" --mesh cube --size 8 --save no --out skipped/result
    WORKING_DIRECTORY "${work}" RESULT_VARIABLE status OUTPUT_VARIABLE output)
if(NOT status STREQUAL "0" OR NOT output MATCHES "RMSE " OR EXISTS "${work}/skipped")
    message(FATAL_ERROR "Disabled export should not create even the output folder")
endif()

# The pulse menu has its own method default and an in-session cache.
# Retry invalid choices, edit the profile and the clock, and check that
# replay exports exactly the same final samples as a new scripted solve.
file(REMOVE "${work}/replay.csv" "${work}/replay.bmp")
string(CONCAT pulse
    "2\n8\n4\n\n"                       # Cube, boundary heating, retry then default ST-WoP
    "0.4\n0.5\n11\n3\n1\n-1\n0.1\n0.05\n0.3\n"
    "16\n\n8\n\n17\n1\n\n"             # No initial export
    "y\n0.5\n0.4\n9\n2\n0.02\n0.14\n"  # Replay a ramp pulse with new timing
    "y\nreplay\n\n\n")
run_session("${pulse}")
string(REGEX MATCHALL "Cache built in" builds "${transcript}")
list(LENGTH builds build_count)
if(NOT build_count EQUAL 1 OR NOT transcript MATCHES "Method \\[3 ST-WoP\\]"
   OR NOT transcript MATCHES "Space-time Walk on Probes" OR NOT transcript MATCHES "Heating starts"
   OR NOT transcript MATCHES "The stop time must be later" OR NOT transcript MATCHES "Replaying cached exits"
   OR NOT transcript MATCHES "CPU 3D heat ST-WoP .*9 frames" OR NOT transcript MATCHES "Starts-only RMSE"
   OR NOT EXISTS "${work}/replay.bmp")
    message(FATAL_ERROR "Guided ST-WoP replay failed\n${transcript}")
endif()
execute_process(COMMAND "${SOLVER}" --method stwop --off 0.14 --on 0.02 --profile ramp --case pulse
    --diffusivity 0.5 --duration 0.4 --frames 9 --size 16 --mesh cube --seed 17 --walks 8 --out scripted
    WORKING_DIRECTORY "${work}" RESULT_VARIABLE status)
execute_process(COMMAND "${CMAKE_COMMAND}" -E compare_files
    "${work}/replay.csv" "${work}/scripted.csv" RESULT_VARIABLE different)
if(NOT status STREQUAL "0" OR different)
    message(FATAL_ERROR "Replayed and scripted pulse estimates differ\n${transcript}")
endif()
file(STRINGS "${work}/replay.csv" columns LIMIT_COUNT 1)
if(NOT columns MATCHES "exact,estimate,error,starts_only,du_dt,du_dkappa,time$")
    message(FATAL_ERROR "Missing time or normalized diffusivity sensitivities")
endif()

# The two baseline methods remain usable on this problem. Spot has no
# analytic pulse solution, so do not advertise or export an error.
foreach(method wos wop stwop)
    execute_process(COMMAND "${SOLVER}" --case pulse --mesh spot --method "${method}" --off 0 --walks 4
        --size 12 --frames 7 --out spot-pulse WORKING_DIRECTORY "${work}"
        RESULT_VARIABLE status OUTPUT_VARIABLE output)
    file(STRINGS "${work}/spot-pulse.csv" columns LIMIT_COUNT 1)
    if(NOT status STREQUAL "0" OR NOT output MATCHES "Estimate only" OR output MATCHES "RMSE"
       OR columns MATCHES "exact|error" OR NOT columns MATCHES "estimate.*time$")
        message(FATAL_ERROR "Incorrect estimate-only export for ${method}\n${output}")
    endif()
endforeach()
