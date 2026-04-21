#include <algorithm>
#include <chrono>
#include <cstdint>
#include <cstdio>
#include <print>
#include <string>
#include <vector>

#include "include/Errors.h"
#include "include/Number_utils.h"
#include "include/Primality.h"
#include "include/Pollard_rho.h"
#include "include/Brillhart_morrison.h"
#include "include/Quadratic_sieve.h"
#include "include/Factorization.h"
#include "include/Discrete_log.h"

using Clock = std::chrono::steady_clock;
using Us = std::chrono::microseconds;


static std::size_t utf8_width(const std::string& s) noexcept {

    std::size_t n = 0u;

    for (unsigned char c : s) {

        if ((c & 0xC0u) != 0x80u) ++n;
    }

    return n;
}

static std::string make_bullets(std::size_t n) {

    std::string r; r.reserve(4u * n);

    for (std::size_t i = 0u; i < n; ++i) {

        if (i) r += ' ';
        r += "•";
    }

    return r;
}

static std::string make_border(std::size_t W) {

    return make_bullets((W + 1u) / 2u);
}

static std::string str_center(const std::string& s, std::size_t w) {

    const std::size_t v = utf8_width(s);

    if (v >= w) return s;

    const std::size_t pad = w - v;
    return std::string(pad / 2u, ' ') + s + std::string(pad - pad / 2u, ' ');
}

static std::string str_ljust(const std::string& s, std::size_t w) {

    const std::size_t v = utf8_width(s);
    return v < w ? s + std::string(w - v, ' ') : s;
}

static std::pair<std::string, std::size_t> make_section_title( const std::string& title, std::size_t min_w = 0u ) {

    const std::size_t tv = utf8_width(title);
    const std::size_t min_bullets = 3u;
    const std::size_t L = std::max(min_bullets, min_w > tv ? (min_w - tv + 4u) / 4u : min_bullets);
    std::size_t W = 4u * L + tv;
    const std::string extra = (W % 2u == 0u) ? " " : "";

    if (W % 2u == 0u) ++W;

    return { make_bullets(L) + ' ' + extra + title + ' ' + make_bullets(L), W };
}

static std::string to_bin(uint64_t n) {

    if (!n) return "0b0";

    std::string b; b.reserve(66u);

    while (n) { 

        b.push_back(static_cast<char>('0' + (n & 1u))); 
        n >>= 1u; 

    }

    std::reverse(b.begin(), b.end());

    return "0b" + b;
}

static std::string to_hex(uint64_t n) {

    char buf[20];
    std::snprintf(buf, sizeof(buf), "0x%llX", static_cast<unsigned long long>(n));

    return buf;
}


static std::size_t print_input_block(uint64_t n) {

    const std::string dec_s = "  dec : " + std::to_string(n);
    const std::string hex_s = "  hex : " + to_hex(n);
    const std::string bin_s = "  bin : " + to_bin(n);
    const std::size_t cw = std::max({ utf8_width(dec_s), utf8_width(hex_s), utf8_width(bin_s) });
    auto [title_line, W] = make_section_title("Вхідне число", cw);

    std::println("{}", title_line);
    std::println("{}", dec_s);
    std::println("{}", hex_s);
    std::println("{}", bin_s);
    std::println("{}", make_border(W));

    return W;
}

static void run_primality(uint64_t n) {

    const std::size_t in = print_input_block(n);
    bool mr, ss;

    {
        const auto t0 = Clock::now();
        mr = miller_rabin(n);
        const long us = std::chrono::duration_cast<Us>(Clock::now() - t0).count();
        std::println("  Міллер–Рабін       : {}  ({} мкс)", mr ? "ПРОСТЕ" : "СКЛАДЕНЕ", us);
    }

    {
        const auto t0 = Clock::now();
        ss = solovay_strassen(n, 20);
        const long us = std::chrono::duration_cast<Us>(Clock::now() - t0).count();
        std::println("  Соловей–Штрассен   : {}  ({} мкс, k=20)", ss ? "ПРОСТЕ" : "СКЛАДЕНЕ", us);
    }

    std::println("");

    if (mr) std::println("    {} є простим числом", n);
    else    std::println("    {} є складеним — запустіть без --primality для розкладу", n);

    std::println("{}", make_border(in));
}

static void run_benchmark() {

    static constexpr uint64_t kNums[10] = {
        3009182572376191ull, 1021514194991569ull, 4000852962116741ull,
        15196946347083ull,   499664789704823ull,  269322119833303ull,
        679321846483919ull,  96267366284849ull,   61333127792637ull,
        2485021628404193ull,
    };

    auto [title_line, W] = make_section_title( "Benchmark: ρ-Поллард vs Брілхарт–Морісон vs Померанець", 110u);

    std::println("{}", title_line);
    std::println("{:>22} {:>14} {:>14} {:>14} {:>14} {:>14} {:>14}", "n", "Поллард (мкс)", "CFRAC (мкс)", "Померанець (мкс)", "Поллард d", "CFRAC d", "Померанець d");
    std::println("  {}", std::string(W > 2u ? W - 2u : W, '-'));
    for (const uint64_t n : kNums) {

        const auto tp0 = Clock::now();
        const auto rp = pollard_rho(n);
        const long tp = std::chrono::duration_cast<Us>(Clock::now() - tp0).count();
        const auto tc0 = Clock::now();
        const auto rc = brillhart_morrison(n);
        const long tc = std::chrono::duration_cast<Us>(Clock::now() - tc0).count();
        const auto tq0 = Clock::now();
        const auto rq = quadratic_sieve(n);
        const long tq = std::chrono::duration_cast<Us>(Clock::now() - tq0).count();

        std::println("{:>22} {:>14} {:>14} {:>14} {:>14} {:>14} {:>14}", n, tp, tc, tq, rp ? std::to_string(*rp) : "ERR", rc ? std::to_string(*rc) : "ERR", rq ? std::to_string(*rq) : "ERR");

    }

    std::println("{}", make_border(W));
}

static int run_factorize(uint64_t n, const FactorizationConfig& cfg) {

    const std::size_t in = print_input_block(n);
    const auto result = canonicalize(n, cfg);

    if (!result.has_value()) {

        std::println(stderr, "Помилка: {}", error_to_string(result.error())); 
        
        return 1;
    }

    const FactorList& fl = *result;
    const std::string formula = std::to_string(n) + " = " + factors_to_string(fl);

    if (fl.size() > 1u || fl.front().exponent > 1u) {

        const std::string hp = "Просте", he = "Степінь";
        std::size_t wp = utf8_width(hp), we = utf8_width(he);

        for (const auto& e : fl) {

            wp = std::max(wp, std::to_string(e.prime).size());
            we = std::max(we, std::to_string(e.exponent).size());

        }
        const std::size_t row_w = wp + we + 3u;

        auto [title_line, W] = make_section_title("Канонічний розклад", std::max({ in, row_w + 8u, utf8_width(formula) + 8u }));

        const std::size_t margin = W > row_w ? (W - row_w) / 2u : 0u;
        const std::string pad(margin, ' ');
        const std::string sep = std::string(row_w, '-');
        const std::string ver = "Перевірка: Π p_i^e_i = " + std::to_string(n);

        std::println("{}", title_line);
        std::println("{}", str_center(formula, W));
        std::println("{}{}", pad, sep);
        std::println("{}{} • {}", pad, str_center(hp, wp), str_center(he, we));
        std::println("{}{}", pad, sep);

        for (const auto& e : fl) std::println("{}{} • {}", pad, str_center(std::to_string(e.prime), wp), str_center(std::to_string(e.exponent), we));

        std::println("{}{}", pad, sep);
        std::println("{}", str_center(ver, W));

        if (!verify_factorization(fl, n)) {
            std::println(stderr, "Перевірка провалена!"); return 1;
        }

        std::println("{}", make_border(W));
    }
    else {

        auto [title_line, W] = make_section_title("Канонічний розклад", std::max({ in, utf8_width(formula) + 8u }));
        const std::string ver = "Перевірка: Π p_i^e_i = " + std::to_string(n);

        std::println("{}", title_line);
        std::println("{}", str_center(formula, W));
        std::println("{}", str_center(ver, W));
        std::println("{}", make_border(W));

    }

    return 0;
}

static std::size_t print_dlog_input(uint64_t p, uint64_t alpha, uint64_t beta) {

    const std::string sp = "  p  =  " + std::to_string(p);
    const std::string sa = "  α  =  " + std::to_string(alpha);
    const std::string sb = "  β  =  " + std::to_string(beta);

    const std::size_t cw = std::max({ utf8_width(sp), utf8_width(sa), utf8_width(sb) });

    auto [title_line, W] = make_section_title("Задача дискретного логарифму", cw);

    std::println("{}", title_line);
    std::println("{}", sp);
    std::println("{}", sa);
    std::println("{}", sb);
    std::println("{}", make_border(W));
    return W;

}

static void print_dlog_result( const std::string& algo_name, uint64_t p, uint64_t alpha, uint64_t beta, const std::expected<uint64_t, Error>& res, double elapsed_ms, std::size_t min_w) {

    auto [title_line, W] = make_section_title(algo_name, min_w);
    std::println("{}", title_line);

    if (!res.has_value()) {

        std::println("  Помилка: {}", error_to_string(res.error()));
        std::println("  час  =  {:.3f} мс", elapsed_ms);
        std::println("{}", make_border(W));

        return;
    }

    const uint64_t x = *res;
    const uint64_t check = modpow(alpha, x, p);
    const bool ok = (check == beta);

    std::println("  x    =  {}", x);
    std::println("  час  =  {:.3f} мс", elapsed_ms);
    std::println("  {}^{} mod {} = {}  {}", alpha, x, p, check, ok ? "(вірно)" : "(ПОМИЛКА!)");
    std::println("{}", make_border(W));

    if (ok) std::println("  -> відповідь: {}", x);

}

static double ms(Clock::time_point t0) noexcept {

    return std::chrono::duration<double, std::milli>(Clock::now() - t0).count();
}


static int run_dlog_sph(uint64_t p, uint64_t alpha, uint64_t beta) {

    const auto in = print_dlog_input(p, alpha, beta);
    const auto t0 = Clock::now();
    const auto res = sph(p, alpha, beta);

    print_dlog_result("Сільвер-Поліг-Геллман", p, alpha, beta, res, ms(t0), in);
    return res.has_value() ? 0 : 1;
}

static int run_dlog_brute(uint64_t p, uint64_t alpha, uint64_t beta) {

    const auto in = print_dlog_input(p, alpha, beta);
    const auto t0 = Clock::now();
    const auto res = brute_force_dlp(p, alpha, beta);

    print_dlog_result("Повний перебір", p, alpha, beta, res, ms(t0), in);
    return res.has_value() ? 0 : 1;
}

static int run_dlog_both(uint64_t p, uint64_t alpha, uint64_t beta) {

    const auto in = print_dlog_input(p, alpha, beta);

    const auto t_sph = Clock::now();
    const auto res_sph = sph(p, alpha, beta);
    const double dt_sph = ms(t_sph);

    const auto t_bf = Clock::now();
    const auto res_bf = brute_force_dlp(p, alpha, beta);
    const double dt_bf = ms(t_bf);

    const std::string ans_sph = res_sph.has_value() ? std::to_string(*res_sph) : "(не знайдено)";
    const std::string ans_bf = res_bf.has_value() ? std::to_string(*res_bf) : (res_bf.error() == Error::DiscreteLogNotFound && dt_bf >= 299'000.0) ? "(тайм-аут)" : "(не знайдено)";

    char s_sph[32], s_bf[32];
    std::snprintf(s_sph, sizeof(s_sph), "%.3f", dt_sph);
    std::snprintf(s_bf, sizeof(s_bf), "%.3f", dt_bf);

    const std::string algo_sph = "Сільвер-Поліг-Геллман";
    const std::string algo_bf = "Повний перебір";
    const std::string h_algo = "Алгоритм";
    const std::string h_ans = "Відповідь";
    const std::string h_time = "Час (мс)";

    const std::size_t w_algo = std::max({ utf8_width(h_algo), utf8_width(algo_sph), utf8_width(algo_bf) });
    const std::size_t w_ans = std::max({ utf8_width(h_ans),  utf8_width(ans_sph),  utf8_width(ans_bf) });
    const std::size_t w_time = std::max({ utf8_width(h_time), utf8_width(s_sph),    utf8_width(s_bf) });
    const std::size_t row_w = w_algo + w_ans + w_time + 6u;

    auto [title_line, W] = make_section_title("Порівняння алгоритмів", std::max(in, row_w + 4u));
    const std::size_t margin = W > row_w ? (W - row_w) / 2u : 0u;
    const std::string pad(margin, ' ');
    const std::string sep(row_w, '-');

    std::println("{}", title_line);
    std::println("{}{}  {}  {}", pad, str_ljust(h_algo, w_algo), str_center(h_ans, w_ans), str_center(h_time, w_time));
    std::println("{}{}", pad, sep);
    std::println("{}{}  {}  {}", pad, str_ljust(algo_sph, w_algo), str_center(ans_sph, w_ans), str_center(s_sph, w_time));
    std::println("{}{}  {}  {}", pad, str_ljust(algo_bf, w_algo), str_center(ans_bf, w_ans), str_center(s_bf, w_time));
    std::println("{}{}", pad, sep);
    std::println("{}", make_border(W));

    return (res_sph.has_value() || res_bf.has_value()) ? 0 : 1;
}


static void print_help(const std::string& prog) {

    const std::vector<std::string> lines = {

        "Використання: " + prog + " [АРГУМЕНТИ] ЧИСЛО",
        "              " + prog + " --dlog p alpha beta",
        "              " + prog + " --primality ЧИСЛО",
        "              " + prog + " --benchmark",
        "",
        "ДИСКРЕТНИЙ ЛОГАРИФМ (Lab2):",
        "  --dlog        Алгоритм Сільвера-Поліга-Геллмана",
        "  --dlog-brute  Повний перебір (тайм-аут 5 хв)",
        "  --dlog-both   Обидва методи з порівнянням часу",
        "",
        "ПРАПОРЦІ ФАКТОРИЗАЦІЇ (Lab1):",
        "  --use-mr       Тест простоти     : Міллер–Рабін [дефолт]",
        "  --use-ss       Тест простоти     : Соловей–Штрассен (k=20)",
        "  --use-td       Пробні ділення    : прості ≤ 47 [дефолт]",
        "  --use-pascal   Пробні ділення    : метод Паскаля",
        "  --use-cfrac    Велика факторизація: Брілхарт–Морісон [дефолт]",
        "  --pom          Велика факторизація: Метод Померанця (QS)",
        "",
        "ІНШІ РЕЖИМИ:",
        "  -p, --primality   Тест простоти (MR + SS обидва)",
        "  -b, --benchmark   Порівняння алгоритмів факторизації",
        "  -h, --help        Ця довідка",
        "",
        "ФОРМАТИ ЧИСЛА:",
        "  decimal       : 691534156424661573",
        "  hexadecimal   : 0x998D2A6BFBDCA45",
        "  binary        : 0b100101110...",
        "",
        "ПРИКЛАДИ:",
        "  " + prog + " --dlog 1000000007 5 123456789",
        "  " + prog + " --dlog-both 199501 2 12345",
        "  " + prog + " --dlog-brute 89 3 30",
        "  " + prog + " 691534156424661573",
        "  " + prog + " --pom 691534156424661573",
        "  " + prog + " --primality 1000000007",
        "  " + prog + " --benchmark",

    };

    std::size_t cw = 0u;
    for (const auto& l : lines) cw = std::max(cw, utf8_width(l));
    auto [title_line, TW] = make_section_title("Довідка", cw + 4u);
    const std::size_t cw_box = TW > 4u ? TW - 4u : cw;
    std::println("{}", title_line);
    for (const auto& l : lines) std::println("• {} •", str_ljust(l, cw_box));
    std::println("{}", make_border(TW));

}



struct Args {

    enum class Mode : uint8_t {

        Factorize, Primality, Benchmark, Help,
        DlogSph, DlogBrute, DlogBoth,

    };

    Mode mode = Mode::Factorize;
    FactorizationConfig cfg;
    std::string number_str;
    std::string p_str, alpha_str, beta_str;
    bool error = false;
    std::string error_msg;

};

static Args parse_args(int argc, char** argv) noexcept {

    Args a;
    for (int i = 1; i < argc; ++i) {
        const std::string arg = argv[i];

        if (arg == "-h" || arg == "--help") { a.mode = Args::Mode::Help;  return a; }
        else if (arg == "-p" || arg == "--primality") a.mode = Args::Mode::Primality;
        else if (arg == "-b" || arg == "--benchmark") a.mode = Args::Mode::Benchmark;
        else if (arg == "--dlog") a.mode = Args::Mode::DlogSph;
        else if (arg == "--dlog-brute") a.mode = Args::Mode::DlogBrute;
        else if (arg == "--dlog-both") a.mode = Args::Mode::DlogBoth;

        else if (arg == "--use-mr") a.cfg.primality = FactorizationConfig::Primality::MillerRabin;
        else if (arg == "--use-ss") a.cfg.primality = FactorizationConfig::Primality::SolovayStrassen;
        else if (arg == "--use-td") a.cfg.trial_div = FactorizationConfig::TrialDiv::Small;
        else if (arg == "--use-pascal") a.cfg.trial_div = FactorizationConfig::TrialDiv::Pascal;
        else if (arg == "--use-cfrac") a.cfg.large_algo = FactorizationConfig::LargeAlgo::BrillhartMorrison;
        else if (arg == "--pom") a.cfg.large_algo = FactorizationConfig::LargeAlgo::Pomeranz;

        else if (!arg.empty() && arg.front() != '-') {

            const bool is_dlog = (a.mode == Args::Mode::DlogSph || a.mode == Args::Mode::DlogBrute || a.mode == Args::Mode::DlogBoth);

            if (is_dlog) {

                if (a.p_str.empty())     a.p_str = arg;
                else if (a.alpha_str.empty()) a.alpha_str = arg;
                else if (a.beta_str.empty())  a.beta_str = arg;
                else { a.error = true; a.error_msg = "Забагато аргументів для --dlog."; return a; }

            }
            else {

                if (!a.number_str.empty()) {

                    a.error = true; 
                    a.error_msg = "Вказано більше одного числа."; 

                    return a;
                }

                a.number_str = arg;
            }
        }

        else {
            a.error = true;
            a.error_msg = "Невідомий аргумент: " + arg; 

            return a; 
        }

    }

    return a;
}



int main(int argc, char** argv) {

    const std::string prog = (argc > 0) ? argv[0] : "./Lab2";
    if (argc < 2) { print_help(prog); return 0; }

    const Args args = parse_args(argc, argv);
    if (args.error) {

        std::println(stderr, "Помилка: {}", args.error_msg);
        std::println(stderr, "Запустіть {} --help для довідки.", prog);

        return 1;
    }

    if (args.mode == Args::Mode::Help) { print_help(prog);   return 0; }
    if (args.mode == Args::Mode::Benchmark) { run_benchmark();    return 0; }

    const bool is_dlog = (args.mode == Args::Mode::DlogSph || args.mode == Args::Mode::DlogBrute || args.mode == Args::Mode::DlogBoth);

    if (is_dlog) {

        if (args.p_str.empty() || args.alpha_str.empty() || args.beta_str.empty()) {

            std::println(stderr, "Помилка: --dlog потребує трьох аргументів: p alpha beta.");
            std::println(stderr, "Запустіть {} --help для довідки.", prog);

            return 1;
        }

        const auto pp = parse_number(args.p_str);
        const auto pa = parse_number(args.alpha_str);
        const auto pb = parse_number(args.beta_str);

        if (!pp) { std::println(stderr, "Помилка (p): {}", error_to_string(pp.error())); return 1; }
        if (!pa) { std::println(stderr, "Помилка (alpha): {}", error_to_string(pa.error())); return 1; }
        if (!pb) { std::println(stderr, "Помилка (beta): {}", error_to_string(pb.error())); return 1; }

        const uint64_t p = *pp, alpha = *pa, beta = *pb;

        if (p < 3u) { std::println(stderr, "Помилка: p має бути простим ≥ 3."); return 1; }
        if (alpha == 0u || alpha >= p) { std::println(stderr, "Помилка: alpha ∈ [1, p−1]."); return 1; }
        if (beta == 0u || beta >= p) { std::println(stderr, "Помилка: beta  ∈ [1, p−1]."); return 1; }

        switch (args.mode) {

        case Args::Mode::DlogSph:   return run_dlog_sph(p, alpha, beta);
        case Args::Mode::DlogBrute: return run_dlog_brute(p, alpha, beta);
        case Args::Mode::DlogBoth:  return run_dlog_both(p, alpha, beta);

        default: return 0;

        }
    }

    if (args.number_str.empty()) {

        std::println(stderr, "Помилка: не вказано число.");
        std::println(stderr, "Запустіть {} --help для довідки.", prog);

        return 1;
    }

    const auto parsed = parse_number(args.number_str);

    if (!parsed.has_value()) {

        std::println(stderr, "Помилка парсингу: {}", error_to_string(parsed.error()));

        return 1;
    }
    switch (args.mode) {

    case Args::Mode::Primality: run_primality(*parsed); return 0;
    case Args::Mode::Factorize: return run_factorize(*parsed, args.cfg);
    default: return 0;

    }
}