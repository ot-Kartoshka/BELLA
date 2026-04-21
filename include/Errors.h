#pragma once
#include <string_view>


enum class Error {
    InvalidInput,  
    ParseError,  
    Overflow,   
    NotANumber,     
    FactorNotFound, 
    PrimeInput,   
    TrivialFactor,
    DiscreteLogNotFound,
    InvalidGenerator,
    InvalidModulus
};

std::string_view error_to_string(Error err);