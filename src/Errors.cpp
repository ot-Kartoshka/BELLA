#include "../include/Errors.h"

std::string_view error_to_string(Error err) {
    switch (err) {
    case Error::InvalidInput:           return "Некоректний ввід: порожній рядок або відсутній параметр.";
    case Error::ParseError:             return "Помилка розбору: некоректний формат числа (очікується dec / 0xHEX / 0bBIN).";
    case Error::Overflow:               return "Переповнення: число перевищує 2^(64) - 1 (18 446 744 073 709 551 615).";
    case Error::NotANumber:             return "Рядок містить недопустимий символ для вказаної основи числення.";
    case Error::FactorNotFound:         return "я не можу знайти канонiчний розклад числа :(";
    case Error::PrimeInput:             return "Число є простим: нетривіального дільника не існує.";
    case Error::TrivialFactor:          return "Знайдено тривіальний дільник (1 або n) — результат неінформативний.";
    case Error::DiscreteLogNotFound:    return "Дискретний логарифм не знайдено.";
    case Error::InvalidGenerator:       return "Некоректний генератор (основа).";
    case Error::InvalidModulus:         return "Некоректний модуль (p має бути > 1).";
	default: 				            return "Невідома помилка.";
    }
}


