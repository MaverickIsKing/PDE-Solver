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
    set(transcript "${output}" PARENT_SCOPE)
endfunction()

# Neither cancelling a prompt nor closing stdin should kick off an automatic run.
run_session("\nq\n")
run_session("\n\n")
if(EXISTS "${work}/field.csv" OR EXISTS "${work}/field.bmp")
    message(FATAL_ERROR "Cancelled setup produced output")
endif()

string(REPEAT "\n" 9 defaults)
run_session("${defaults}\n")
if(NOT transcript MATCHES "CPU WoP .*32 walks per probe .*seed 1"
   OR NOT EXISTS "${work}/field.csv" OR NOT EXISTS "${work}/field.bmp")
    message(FATAL_ERROR "Blank answers did not run the default example\n${transcript}")
endif()

# Choose Cube, WoS and Poisson. Correct invalid size, X, walk count, epsilon
# and seed entries, then run a constant case using the previous settings.
string(CONCAT first
    "2\n2\n2\n"                       # Mesh, method and problem
    "0\n16\n9\n0.25\n"                # Image size and slice position
    "0\n4\nnan\n0.001\n-1\n42\n"      # Walks, tolerance and seed
    "\"cube test\"\n")
string(CONCAT second
    "y\n\n\n3\n\nm\n"                # Another solve, constant case at midpoint
    "\n\n\n\n"                       # Reuse walks, tolerance, seed and prefix
    "\n\n\n")                        # Decline overwrite, accept new name and quit
run_session("${first}${second}")
if(NOT transcript MATCHES "CPU WoS .*4 walks per query .*seed 42"
   OR NOT transcript MATCHES "Output already exists" OR NOT transcript MATCHES "Field range \\[1, 1\\]")
    message(FATAL_ERROR "Settings, retry or repeat failed\n${transcript}")
endif()
file(STRINGS "${work}/cube test.csv" rows LIMIT_COUNT 2)
list(GET rows 1 sample)
if(NOT sample MATCHES "^[0-9]+,[0-9]+,0[.]25," OR NOT EXISTS "${work}/cube test_1.bmp")
    message(FATAL_ERROR "First result was overwritten or second output is missing")
endif()
