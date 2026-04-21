# CMakeList.txt: проект CMake для Lab2; включите исходный код и определения,
# укажите здесь логику для конкретного проекта.
#
cmake_minimum_required (VERSION 3.28)

set(CMAKE_CXX_STANDARD 23)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)

# Включение горячей перезагрузки для компиляторов MSVC, если поддерживается.
if (POLICY CMP0141)
  cmake_policy(SET CMP0141 NEW)
  set(CMAKE_MSVC_DEBUG_INFORMATION_FORMAT "$<IF:$<AND:$<C_COMPILER_ID:MSVC>,$<CXX_COMPILER_ID:MSVC>>,$<$<CONFIG:Debug,RelWithDebInfo>:EditAndContinue>,$<$<CONFIG:Debug,RelWithDebInfo>:ProgramDatabase>>")
endif()

project ("Lab2")

# Добавьте источник в исполняемый файл этого проекта.
add_executable (Lab2  "main.cpp" "main.cpp" "include/Errors.h" "src/Errors.cpp" "include/Number_utils.h" "src/Number_utils.cpp" "include/Primality.h" "src/Primality.cpp" "include/Trial_division.h" "src/Trial_division.cpp" "include/Pollard_rho.h" "src/Pollard_rho.cpp" "include/Brillhart_morrison.h" "src/Brillhart_morrison.cpp" "include/Factorization.h" "src/Factorization.cpp" "include/Quadratic_sieve.h" "src/Quadratic_sieve.cpp"
"include/Discrete_log.h" "src/Discrete_log.cpp")

# TODO: Добавьте тесты и целевые объекты, если это необходимо.
