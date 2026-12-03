find_package(Python3 REQUIRED COMPONENTS Interpreter)

# One small schedule for every check (no guarantee: the answers are checked, and some are rejected below)
set(small_schedule "--depth 1 --probes 3 --root-factor 0")
set(statistics_extremal_prices searches attracted strategy_searches probes queries lp_solves time_lp time_algorithm)
set(statistics_extremal_prices_paper_opt ${statistics_extremal_prices}
    certified certified_vertices early_leaves majority_stops)
set(statistics_extremal_prices_extended ${statistics_extremal_prices_paper_opt} searched_vertices)
# Games each variant solves with that schedule: all solve games/tiny, paper_opt and extended also games/tiny_paper_opt
set(suites_extremal_prices --suite ${CMAKE_CURRENT_SOURCE_DIR}/games/tiny)
set(suites_extremal_prices_paper_opt ${suites_extremal_prices} --suite ${CMAKE_CURRENT_SOURCE_DIR}/games/tiny_paper_opt)
set(suites_extremal_prices_extended ${suites_extremal_prices_paper_opt})
# Games whose answer with that schedule is wrong and must be rejected by the check
set(rejected_extremal_prices games/tiny_paper_opt/two_mixed.dot games/tiny_paper_opt/two_cycle.dot)
set(rejected_extremal_prices_paper_opt games/rejected/three_odd.dot)
set(rejected_extremal_prices_extended games/rejected/three_odd.dot)

foreach(variant IN ITEMS extremal_prices extremal_prices_paper_opt extremal_prices_extended)
    set(solver $<TARGET_FILE:ggg_parity_solver_${variant}>)

    # Winning regions against Zielonka's algorithm, and strategies that win them (check_solvers.py, from ggg)
    foreach(aspect regions strategies)
        add_test(NAME ${variant}.${aspect}
            COMMAND Python3::Interpreter ${CMAKE_CURRENT_SOURCE_DIR}/check_solvers.py parity ${suites_${variant}}
                    --aspect ${aspect} --timeout 900 --solver ${solver} --solver-args ${small_schedule})
    endforeach()

    # Exactly the documented statistics, in JSON and plain output
    add_test(NAME ${variant}.statistics
        COMMAND Python3::Interpreter ${CMAKE_CURRENT_SOURCE_DIR}/check_statistics.py --solver-args ${small_schedule}
                ${solver} ${CMAKE_CURRENT_SOURCE_DIR}/games/tiny/one_even.dot ${statistics_${variant}})

    # A wrong answer is rejected by the check instead of being printed
    foreach(game IN LISTS rejected_${variant})
        get_filename_component(name ${game} NAME_WE)
        add_test(NAME ${variant}.rejects.${name}
            COMMAND ${solver} --depth 1 --probes 3 --root-factor 0 ${CMAKE_CURRENT_SOURCE_DIR}/${game})
        set_tests_properties(${variant}.rejects.${name} PROPERTIES PASS_REGULAR_EXPRESSION "the answer does not check")
    endforeach()

    # Bad schedules are command-line errors (exit code 2)
    foreach(option IN ITEMS "--depth;2" "--depth;-1" "--depth;257" "--probes;4" "--root-factor;3")
        string(REGEX REPLACE "^--([a-z-]+);(.*)$" "\\1=\\2" name "${option}")
        add_test(NAME ${variant}.option.${name}
            COMMAND ${solver} ${option} ${CMAKE_CURRENT_SOURCE_DIR}/games/tiny/one_even.dot)
        set_tests_properties(${variant}.option.${name} PROPERTIES PASS_REGULAR_EXPRESSION "must be (odd|even)")
    endforeach()
endforeach()

# The extended variant's --threads: the same answers on 2 threads, and bad values are command-line errors
add_test(NAME extremal_prices_extended.regions.threads
    COMMAND Python3::Interpreter ${CMAKE_CURRENT_SOURCE_DIR}/check_solvers.py parity ${suites_extremal_prices_extended}
            --aspect regions --timeout 900 --solver $<TARGET_FILE:ggg_parity_solver_extremal_prices_extended>
            --solver-args "${small_schedule} --threads 2")
foreach(value IN ITEMS 0 1025)
    add_test(NAME extremal_prices_extended.option.threads=${value}
        COMMAND $<TARGET_FILE:ggg_parity_solver_extremal_prices_extended> --threads ${value}
                ${CMAKE_CURRENT_SOURCE_DIR}/games/tiny/one_even.dot)
    set_tests_properties(extremal_prices_extended.option.threads=${value}
        PROPERTIES PASS_REGULAR_EXPRESSION "--threads must be from 1 to 1024")
endforeach()
