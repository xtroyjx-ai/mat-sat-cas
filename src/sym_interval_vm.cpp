// SPDX-License-Identifier: LGPL-3.0-or-later
// Copyright (C) 2026 Troy Jacobs

#include "mat_sat_cas/sym_interval_vm.hpp"
#include <symengine/add.h>
#include <symengine/constants.h>
#include <symengine/derivative.h>
#include <symengine/eval_double.h>
#include <symengine/functions.h>
#include <symengine/integer.h>
#include <symengine/mul.h>
#include <symengine/parser.h>
#include <symengine/pow.h>
#include <symengine/rational.h>
#include <symengine/real_double.h>
#include <symengine/sets.h>
#include <symengine/symbol.h>
#include <symengine/visitor.h>

#include <algorithm>
#include <cctype>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <limits>
#include <stdexcept>

namespace mat_sat_cas {

namespace {
using SymEngine::Basic;
using SymEngine::RCP;
using SymEngine::Symbol;

// Parses observable naming convention:
//   mean_<Sub>_<Prop>, sum_<Sub>_<Prop>, frac_<Sub>_<Ion>, count_<Sub>_<Ion>
ObservableBinding bind_observable_symbol(const std::string& sym_name, const CrystalTopology& topo) {
    auto split_pos = sym_name.find('_');
    if (split_pos == std::string::npos) {
        throw std::invalid_argument("Invalid observable symbol '" + sym_name +
            "'. Expected prefix mean_, sum_, frac_, or count_.");
    }
    const std::string prefix = sym_name.substr(0, split_pos);
    const std::string rest   = sym_name.substr(split_pos + 1);

    // Match the LONGEST sublattice name that prefixes `rest` ("B_oct" must win over "B")
    std::size_t matched_sub = topo.sublattices.size();
    std::size_t best_len = 0;
    std::string tail;
    for (std::size_t sid = 0; sid < topo.sublattices.size(); ++sid) {
        const std::string tag = topo.sublattices[sid].name + "_";
        if (tag.size() > best_len && rest.size() > tag.size() && rest.rfind(tag, 0) == 0) {
            best_len = tag.size();
            matched_sub = sid;
            tail = rest.substr(tag.size());
        }
    }
    if (matched_sub == topo.sublattices.size() || tail.empty()) {
        throw std::invalid_argument("Observable '" + sym_name + "' does not match any sublattice.");
    }

    const auto& sub = topo.sublattices[matched_sub];
    // Outward-rounded 1/N; the only interval arithmetic during compilation, so the round-upward
    // scope is kept to this expression (SymEngine parsing runs in the caller's rounding mode)
    const IvalFast inv_n = [&] {
        RoundUpwardScope rounding;
        return sub.site_indices.empty()
            ? IvalFast(1.0, 1.0)
            : IvalFast(1.0, 1.0) / IvalFast(static_cast<double>(sub.site_indices.size()));
    }();

    ObservableBinding b;
    b.symbol_name = sym_name;
    b.sublattice_id = matched_sub;
    b.species_contrib.assign(sub.species.size(), 0.0);

    if (prefix == "mean" || prefix == "sum") {
        b.kind = (prefix == "mean") ? ObsKind::SUBLATTICE_MEAN_PROP : ObsKind::SUBLATTICE_SUM_PROP;
        b.scale_factor = (prefix == "mean") ? inv_n : IvalFast(1.0, 1.0);
        for (std::size_t s = 0; s < sub.species.size(); ++s) {
            auto it = sub.species[s].props.find(tail);
            if (it == sub.species[s].props.end()) {
                throw std::invalid_argument("Species '" + sub.species[s].symbol +
                    "' missing property '" + tail + "' required by '" + sym_name + "'.");
            }
            if (!std::isfinite(it->second)) {
                throw std::invalid_argument("Species '" + sub.species[s].symbol + "' has non-finite property '" +
                                            tail + "' required by '" + sym_name + "'.");
            }
            b.species_contrib[s] = it->second;
        }
    } else if (prefix == "frac" || prefix == "count") {
        b.kind = (prefix == "frac") ? ObsKind::SPECIES_FRAC : ObsKind::SPECIES_COUNT;
        b.scale_factor = (prefix == "frac") ? inv_n : IvalFast(1.0, 1.0);
        bool found = false;
        for (std::size_t s = 0; s < sub.species.size(); ++s) {
            if (sanitize_chem_token(sub.species[s].symbol) == tail || sub.species[s].symbol == tail) {
                b.species_contrib[s] = 1.0;
                b.target_species_idx = s;
                found = true;
                break;
            }
        }
        if (!found) {
            throw std::invalid_argument("Species token '" + tail + "' not found in sublattice '" + sub.name + "'.");
        }
    } else {
        throw std::invalid_argument("Unknown observable prefix '" + prefix + "' in '" + sym_name + "'.");
    }
    return b;
}

// Rewrites decimal literals as exact rationals ("0.945" -> "(945/1000)", "1e-3" -> "(1/1000)")
// so SymEngine folds constants exactly instead of in rounded double arithmetic.
// Digits inside identifiers (e.g. frac_B_Zr4_p) are left untouched.
constexpr long long kMaxDecimalExp10 = 400;
constexpr long long kMaxDecimalScale = 800;

std::string decimals_to_rationals(const std::string& in) {
    std::string out;
    out.reserve(in.size() + 16);
    std::size_t i = 0;
    const auto is_digit = [](char c) { return c >= '0' && c <= '9'; };
    while (i < in.size()) {
        const char c = in[i];
        if (std::isalpha(static_cast<unsigned char>(c)) || c == '_') {
            while (i < in.size() && (std::isalnum(static_cast<unsigned char>(in[i])) || in[i] == '_')) {
                out.push_back(in[i++]);
            }
            continue;
        }
        const bool starts_number = is_digit(c) || (c == '.' && i + 1 < in.size() && is_digit(in[i + 1]));
        if (!starts_number) {
            out.push_back(c);
            ++i;
            continue;
        }
        std::string int_part, frac_part;
        while (i < in.size() && is_digit(in[i])) int_part.push_back(in[i++]);
        bool is_decimal = false;
        if (i < in.size() && in[i] == '.') {
            is_decimal = true;
            ++i;
            while (i < in.size() && is_digit(in[i])) frac_part.push_back(in[i++]);
        }
        long long exp10 = 0;
        if (i < in.size() && (in[i] == 'e' || in[i] == 'E')) {
            std::size_t j = i + 1;
            bool neg = false;
            if (j < in.size() && (in[j] == '+' || in[j] == '-')) neg = (in[j++] == '-');
            if (j < in.size() && is_digit(in[j])) {
                is_decimal = true;
                std::string e_digits;
                while (j < in.size() && is_digit(in[j])) e_digits.push_back(in[j++]);
                const std::size_t ez = e_digits.find_first_not_of('0');
                e_digits = (ez == std::string::npos) ? "0" : e_digits.substr(ez);
                // Doubles span ~1e-324 .. 1e308; anything far outside is an error, not a
                // billion-digit rational
                if (e_digits.size() > 4 || std::stoll(e_digits) > kMaxDecimalExp10) {
                    throw std::invalid_argument("Decimal exponent out of range (|e| <= " +
                                                std::to_string(kMaxDecimalExp10) + ") in gate expression.");
                }
                exp10 = std::stoll(e_digits) * (neg ? -1 : 1);
                i = j;
            }
        }
        if (!is_decimal) {
            out += int_part;
            continue;
        }
        std::string digits = int_part + frac_part;
        const std::size_t nz = digits.find_first_not_of('0');
        if (nz == std::string::npos) {
            out += "0";
            continue;
        }
        digits = digits.substr(nz);
        const long long scale = static_cast<long long>(frac_part.size()) - exp10;
        if (scale > kMaxDecimalScale || scale < -kMaxDecimalExp10) {
            throw std::invalid_argument("Decimal literal has too many digits for exact conversion in gate expression.");
        }
        if (scale > 0) {
            out += "(" + digits + "/1" + std::string(static_cast<std::size_t>(scale), '0') + ")";
        } else {
            out += "(" + digits + std::string(static_cast<std::size_t>(-scale), '0') + ")";
        }
    }
    return out;
}

// Exact value of a finite double as a SymEngine rational (every double is dyadic)
RCP<const Basic> exact_value_of(double d) {
    int e = 0;
    const double m = std::frexp(d, &e); // d = m * 2^e with 0.5 <= |m| < 1
    const auto mantissa = static_cast<long long>(std::ldexp(m, 53)); // exact 53-bit integer
    return SymEngine::mul(SymEngine::integer(mantissa),
                          SymEngine::pow(SymEngine::integer(2), SymEngine::integer(e - 53)));
}

// Sign of the exact difference a - b for SymEngine numbers
int exact_compare(const RCP<const Basic>& a, const RCP<const Basic>& b) {
    const RCP<const Basic> diff = SymEngine::sub(a, b);
    const auto& n = SymEngine::down_cast<const SymEngine::Number&>(*diff);
    if (n.is_zero()) return 0;
    return n.is_negative() ? -1 : 1;
}

// Tightest double interval that provably contains the exact value of a numeric constant
IvalFast enclose_number(const RCP<const Basic>& node) {
    constexpr double kInf = std::numeric_limits<double>::infinity();
    if (SymEngine::is_a<SymEngine::RealDouble>(*node)) {
        // Only reachable for floats SymEngine produced itself; the true value is unknown beyond
        // having been rounded once, so widen by one ulp each side
        const double d = SymEngine::rcp_static_cast<const SymEngine::RealDouble>(node)->as_double();
        if (!std::isfinite(d)) throw std::invalid_argument("Non-finite constant in gate: " + node->__str__());
        return IvalFast(std::nextafter(d, -kInf), std::nextafter(d, kInf));
    }
    if (!SymEngine::is_a<SymEngine::Integer>(*node) && !SymEngine::is_a<SymEngine::Rational>(*node)) {
        throw std::invalid_argument("Unsupported numeric constant in gate: " + node->__str__());
    }
    const double d = SymEngine::eval_double(*node);
    if (!std::isfinite(d)) {
        throw std::invalid_argument("Gate constant outside double range: " + node->__str__());
    }
    double lo = d, hi = d;
    while (exact_compare(exact_value_of(lo), node) > 0) {
        lo = std::nextafter(lo, -kInf);
        if (!std::isfinite(lo)) throw std::invalid_argument("Gate constant outside double range: " + node->__str__());
    }
    while (exact_compare(exact_value_of(hi), node) < 0) {
        hi = std::nextafter(hi, kInf);
        if (!std::isfinite(hi)) throw std::invalid_argument("Gate constant outside double range: " + node->__str__());
    }
    return IvalFast(lo, hi);
}

constexpr long kMaxIntExponent = 1000000;
constexpr std::size_t kMaxConstantDigits = 1200;  // ~4000-bit numerators/denominators
constexpr long kMaxFoldedExponent = 64;

void check_paren_depth(const std::string& s) {
    std::size_t depth = 0, peak = 0;
    for (char c : s) {
        if (c == '(') peak = std::max(peak, ++depth);
        else if (c == ')' && depth > 0) --depth;
    }
    if (peak > kMaxAstDepth) {
        throw std::invalid_argument("Gate expression nests parentheses deeper than " +
                                    std::to_string(kMaxAstDepth) + " levels.");
    }
}

// Replaces each integer literal (decimals were already rewritten as integer ratios) with a symbol
// __c<k>, recording its exact value. Identical literals share a symbol so SymEngine can still
// cancel e.g. 2*x - 2*x
std::string literals_to_symbols(const std::string& in, std::map<std::string, RCP<const Basic>>& values) {
    std::map<std::string, std::string> name_of;
    std::string out;
    out.reserve(in.size() + 16);
    std::size_t i = 0;
    while (i < in.size()) {
        const char c = in[i];
        if (std::isalpha(static_cast<unsigned char>(c)) || c == '_') {
            const std::size_t start = i;
            while (i < in.size() && (std::isalnum(static_cast<unsigned char>(in[i])) || in[i] == '_')) out.push_back(in[i++]);
            // The literal symbols live in this namespace: a user "__c0" would silently become a number
            if (i - start >= 2 && in[start] == '_' && in[start + 1] == '_') {
                throw std::invalid_argument("Identifier '" + in.substr(start, i - start) +
                                            "' in gate expression: names starting with '__' are reserved.");
            }
            continue;
        }
        if (!std::isdigit(static_cast<unsigned char>(c))) {
            out.push_back(c);
            ++i;
            continue;
        }
        std::string digits;
        while (i < in.size() && std::isdigit(static_cast<unsigned char>(in[i]))) digits.push_back(in[i++]);
        const std::size_t nz = digits.find_first_not_of('0');
        digits = (nz == std::string::npos) ? "0" : digits.substr(nz);
        if (digits.size() > kMaxConstantDigits) {
            throw std::invalid_argument("Integer literal with more than " + std::to_string(kMaxConstantDigits) +
                                        " digits in gate expression.");
        }
        auto [it, fresh] = name_of.try_emplace(digits, "");
        if (fresh) {
            it->second = "__c" + std::to_string(name_of.size() - 1);
            values[it->second] = SymEngine::parse(digits);  // A single integer: nothing to fold
        }
        out += it->second;
    }
    return out;
}

bool constant_too_large(const RCP<const Basic>& v) {
    return v->__str__().size() > 2 * kMaxConstantDigits;
}

class AstCompiler;

// Peak operand-stack depth of a compiled program
std::size_t max_stack_depth(const std::vector<BytecodeInst>& prog) {
    std::size_t sp = 0, peak = 0;
    for (const auto& inst : prog) {
        switch (inst.op) {
            case OpCode::PUSH_CONST: case OpCode::PUSH_OBS: ++sp; break;
            case OpCode::ADD: case OpCode::SUB: case OpCode::MUL: case OpCode::DIV: --sp; break;
            default: break;  // Unary ops leave the depth unchanged
        }
        peak = std::max(peak, sp);
    }
    return peak;
}

class AstCompiler {
public:
    AstCompiler(
        std::vector<ObservableBinding>& obs,
        std::vector<IvalFast>& constants,
        const CrystalTopology& topo,
        const std::map<std::string, RCP<const Basic>>& literals)
        : obs_(obs), constants_(constants), topo_(topo), literals_(literals) {}

    // Emits rest[0] op rest[1] op ... op folded, with `folded` an exact constant
    void compile_folded(const SymEngine::vec_basic& rest, const RCP<const Basic>& folded, bool is_add,
                        std::vector<BytecodeInst>& out) {
        compile(rest[0], out);
        for (std::size_t i = 1; i < rest.size(); ++i) {
            compile(rest[i], out);
            out.push_back({is_add ? OpCode::ADD : OpCode::MUL, 0, 0});
        }
        constants_.push_back(enclose_number(folded));
        out.push_back({OpCode::PUSH_CONST, constants_.size() - 1, 0});
        out.push_back({is_add ? OpCode::ADD : OpCode::MUL, 0, 0});
    }

    // Exact value of a constant subexpression (literal symbols and numbers combined by +, *, and
    // small integer powers), or nullptr if it is not constant or would exceed the size limits.
    // This is the only constant folding: SymEngine never sees the literal values
    RCP<const Basic> exact_constant(const RCP<const Basic>& node) const {
        RCP<const Basic> v;
        if (SymEngine::is_a<SymEngine::Integer>(*node) || SymEngine::is_a<SymEngine::Rational>(*node)) {
            return node;
        }
        if (SymEngine::is_a<Symbol>(*node)) {
            const auto it = literals_.find(SymEngine::rcp_static_cast<const Symbol>(node)->get_name());
            return it == literals_.end() ? RCP<const Basic>() : it->second;
        }
        if (SymEngine::is_a<SymEngine::Add>(*node) || SymEngine::is_a<SymEngine::Mul>(*node)) {
            const bool is_add = SymEngine::is_a<SymEngine::Add>(*node);
            v = is_add ? SymEngine::zero : SymEngine::one;
            for (const auto& a : node->get_args()) {
                const auto av = exact_constant(a);
                if (av.is_null()) return RCP<const Basic>();
                v = is_add ? SymEngine::add(v, av) : SymEngine::mul(v, av);
                if (constant_too_large(v)) return RCP<const Basic>();
            }
        } else if (SymEngine::is_a<SymEngine::Pow>(*node)) {
            const auto& pw = *SymEngine::rcp_static_cast<const SymEngine::Pow>(node);
            const auto b = exact_constant(pw.get_base());
            const auto e = exact_constant(pw.get_exp());
            if (b.is_null() || e.is_null() || !SymEngine::is_a<SymEngine::Integer>(*e)) return RCP<const Basic>();
            if (exact_compare(SymEngine::abs(e), SymEngine::integer(kMaxFoldedExponent)) > 0) return RCP<const Basic>();
            if (b->__str__().size() * static_cast<std::size_t>(
                    std::abs(SymEngine::rcp_static_cast<const SymEngine::Integer>(e)->as_int())) > 2 * kMaxConstantDigits) {
                return RCP<const Basic>();
            }
            if (SymEngine::eq(*b, *SymEngine::zero) && exact_compare(e, SymEngine::zero) < 0) return RCP<const Basic>();
            v = SymEngine::pow(b, e);
        } else {
            return RCP<const Basic>();
        }
        if (!SymEngine::is_a<SymEngine::Integer>(*v) && !SymEngine::is_a<SymEngine::Rational>(*v)) return RCP<const Basic>();
        return v;
    }

    void compile(const RCP<const Basic>& node, std::vector<BytecodeInst>& out) {
        struct DepthGuard {
            std::size_t& d;
            explicit DepthGuard(std::size_t& depth) : d(depth) {
                if (++d > kMaxAstDepth) {
                    --d;
                    throw std::invalid_argument("Gate expression nested deeper than " +
                                                std::to_string(kMaxAstDepth) + " levels.");
                }
            }
            ~DepthGuard() { --d; }
        } depth_guard(depth_);
        if (SymEngine::is_a_Number(*node)) {
            constants_.push_back(enclose_number(node));
            out.push_back({OpCode::PUSH_CONST, constants_.size() - 1, 0});
            return;
        }
        // Constant subexpressions fold exactly (bounded), then become one tight enclosure
        if (!SymEngine::is_a<Symbol>(*node)) {
            if (const auto value = exact_constant(node); !value.is_null()) {
                constants_.push_back(enclose_number(value));
                out.push_back({OpCode::PUSH_CONST, constants_.size() - 1, 0});
                return;
            }
        }
        if (SymEngine::is_a<Symbol>(*node)) {
            const std::string& name = SymEngine::rcp_static_cast<const Symbol>(node)->get_name();
            if (const auto it = literals_.find(name); it != literals_.end()) {
                constants_.push_back(enclose_number(it->second));
                out.push_back({OpCode::PUSH_CONST, constants_.size() - 1, 0});
                return;
            }
            std::size_t idx = find_or_add_obs(name);
            out.push_back({OpCode::PUSH_OBS, idx, 0});
            return;
        }
        if (SymEngine::is_a<SymEngine::Add>(*node) || SymEngine::is_a<SymEngine::Mul>(*node)) {
            // Fold the constant terms / factors of a sum or product into one exact constant
            const bool is_add = SymEngine::is_a<SymEngine::Add>(*node);
            SymEngine::vec_basic rest;
            RCP<const Basic> folded = is_add ? SymEngine::zero : SymEngine::one;
            std::size_t n_const = 0;
            for (const auto& a : node->get_args()) {
                const auto v = exact_constant(a);
                RCP<const Basic> next = v.is_null() ? v : (is_add ? SymEngine::add(folded, v) : SymEngine::mul(folded, v));
                if (!v.is_null() && !constant_too_large(next)) {
                    folded = next;
                    ++n_const;
                } else {
                    rest.push_back(a);
                }
            }
            if (n_const >= 2 && !rest.empty()) {
                const auto rebuilt = is_add ? SymEngine::add(SymEngine::add(rest), folded)
                                            : SymEngine::mul(SymEngine::mul(rest), folded);
                if (!SymEngine::eq(*rebuilt, *node)) {
                    compile_folded(rest, folded, is_add, out);
                    return;
                }
            }
        }
        if (SymEngine::is_a<SymEngine::Add>(*node)) {
            const auto args = node->get_args();
            compile(args[0], out);
            for (std::size_t i = 1; i < args.size(); ++i) {
                compile(args[i], out);
                out.push_back({OpCode::ADD, 0, 0});
            }
            return;
        }
        if (SymEngine::is_a<SymEngine::Mul>(*node)) {
            const auto args = node->get_args();
            // Detect -1 * X to emit unary NEG cleanly
            if (args.size() == 2 && SymEngine::eq(*args[0], *SymEngine::minus_one)) {
                compile(args[1], out);
                out.push_back({OpCode::NEG, 0, 0});
                return;
            }
            compile(args[0], out);
            for (std::size_t i = 1; i < args.size(); ++i) {
                compile(args[i], out);
                out.push_back({OpCode::MUL, 0, 0});
            }
            return;
        }
        if (SymEngine::is_a<SymEngine::Pow>(*node)) {
            const auto& pw = *SymEngine::rcp_static_cast<const SymEngine::Pow>(node);
            const auto base = pw.get_base();
            const auto exp_node = pw.get_exp();

            // SymEngine has no Exp node: exp(x) is represented as Pow(E, x)
            if (SymEngine::eq(*base, *SymEngine::E)) {
                compile(exp_node, out);
                out.push_back({OpCode::EXP, 0, 0});
                return;
            }
            // Constant exponents are evaluated exactly (literals arrive as symbols); a constant too
            // large to fold safely takes the general exp(e * log(b)) path below
            const auto exp_value = exact_constant(exp_node);
            const auto exp = exp_value.is_null() ? exp_node : exp_value;

            if (SymEngine::is_a<SymEngine::Integer>(*exp)) {
                const auto big = SymEngine::integer(kMaxIntExponent);
                if (exact_compare(SymEngine::abs(exp), big) > 0) {
                    throw std::invalid_argument("Integer exponent too large in gate: " + exp->__str__());
                }
                const int n = static_cast<int>(
                    SymEngine::rcp_static_cast<const SymEngine::Integer>(exp)->as_int());
                // Literals reach SymEngine as symbols, so x^1 and x^0 are not simplified away and
                // must not fall through to POW_REAL (no claim for a base that can be negative)
                if (n == 1) {
                    compile(base, out);
                    return;
                }
                if (n == 0) {
                    compile(base, out);  // Still evaluated: an undefined base stays undefined
                    out.push_back({OpCode::POW_INT, 0, 0});
                    return;
                }
                if (n == 2) {
                    compile(base, out);
                    out.push_back({OpCode::SQUARE, 0, 0});
                    return;
                }
                if (n == -1) {
                    constants_.push_back(IvalFast(1.0, 1.0));
                    out.push_back({OpCode::PUSH_CONST, constants_.size() - 1, 0});
                    compile(base, out);
                    out.push_back({OpCode::DIV, 0, 0});
                    return;
                }
                if (n > 2) {
                    compile(base, out);
                    out.push_back({OpCode::POW_INT, 0, n});
                    return;
                }
                if (n < -1) {
                    constants_.push_back(IvalFast(1.0, 1.0));
                    out.push_back({OpCode::PUSH_CONST, constants_.size() - 1, 0});
                    compile(base, out);
                    out.push_back({OpCode::POW_INT, 0, -n});
                    out.push_back({OpCode::DIV, 0, 0});
                    return;
                }
            }
            if (SymEngine::is_a<SymEngine::Rational>(*exp)) {
                const auto half = SymEngine::div(SymEngine::integer(1), SymEngine::integer(2));
                const auto three_halves = SymEngine::div(SymEngine::integer(3), SymEngine::integer(2));
                if (SymEngine::eq(*exp, *half)) {
                    compile(base, out);
                    out.push_back({OpCode::SQRT, 0, 0});
                    return;
                }
                if (SymEngine::eq(*exp, *three_halves)) {
                    // x^(3/2) == sqrt(x^3) for non-negative crystal fractions/radii
                    compile(base, out);
                    out.push_back({OpCode::POW_INT, 0, 3});
                    out.push_back({OpCode::SQRT, 0, 0});
                    return;
                }
            }
            if (SymEngine::is_a_Number(*exp)) {
                // Constant real/rational power: monotone on [0, inf), evaluated endpoint-wise so
                // a base touching 0 keeps its exact 0 bound instead of a clamped log
                constants_.push_back(enclose_number(exp));
                const std::size_t exp_index = constants_.size() - 1;  // Before compiling the base,
                compile(base, out);                                    // which may add constants too
                out.push_back({OpCode::POW_REAL, exp_index, 0});
                return;
            }
            // General fallback for symbolic exponents: exp(exp_node * log(base))
            compile(exp, out);
            compile(base, out);
            out.push_back({OpCode::LOG, 0, 0});
            out.push_back({OpCode::MUL, 0, 0});
            out.push_back({OpCode::EXP, 0, 0});
            return;
        }
        if (SymEngine::is_a<SymEngine::Sin>(*node)) {
            compile(node->get_args()[0], out);
            out.push_back({OpCode::SIN, 0, 0});
            return;
        }
        if (SymEngine::is_a<SymEngine::Cos>(*node)) {
            compile(node->get_args()[0], out);
            out.push_back({OpCode::COS, 0, 0});
            return;
        }
        if (SymEngine::is_a<SymEngine::Log>(*node)) {
            compile(node->get_args()[0], out);
            out.push_back({OpCode::LOG, 0, 0});
            return;
        }
        if (SymEngine::is_a<SymEngine::Abs>(*node)) {
            compile(node->get_args()[0], out);
            out.push_back({OpCode::ABS, 0, 0});
            return;
        }
        throw std::invalid_argument("Unsupported SymEngine AST node in interval compiler: " + node->__str__());
    }

private:
    std::vector<ObservableBinding>& obs_;
    std::vector<IvalFast>& constants_;
    const CrystalTopology& topo_;
    const std::map<std::string, RCP<const Basic>>& literals_;
    std::size_t depth_ = 0;

    std::size_t find_or_add_obs(const std::string& name) {
        for (std::size_t i = 0; i < obs_.size(); ++i) {
            if (obs_[i].symbol_name == name) return i;
        }
        if (obs_.size() >= kMaxGateObservables) {
            throw std::invalid_argument("Gate references more than " + std::to_string(kMaxGateObservables) +
                                        " distinct observables; split it into several gates.");
        }
        obs_.push_back(bind_observable_symbol(name, topo_));
        return obs_.size() - 1;
    }
};
} // namespace

SymIntervalGate::SymIntervalGate(
    std::string name, const std::string& expr_leq_zero, const CrystalTopology& topo)
    : name_(std::move(name)), topo_(topo) {

    if (expr_leq_zero.size() > kMaxGateExprBytes) {
        throw std::invalid_argument("Gate expression longer than " + std::to_string(kMaxGateExprBytes) + " bytes.");
    }
    // Every number literal becomes an opaque symbol before parsing: SymEngine evaluates integer
    // powers eagerly while parsing (2^10000000 never returns), and no later limit can stop that.
    // The compiler maps the symbols back to exact values and evaluates constant exponents itself
    // under explicit size limits (exact_constant)
    const std::string rational = decimals_to_rationals(expr_leq_zero);
    check_paren_depth(rational);
    std::map<std::string, RCP<const Basic>> literals;
    const std::string opaque = literals_to_symbols(rational, literals);
    RCP<const Basic> ast = SymEngine::parse(opaque);
    AstCompiler compiler(obs_, constants_, topo_, literals);
    compiler.compile(ast, program_);
    if (max_stack_depth(program_) > kMaxVmStack) {
        throw std::invalid_argument("Gate expression needs an evaluation stack deeper than " +
                                    std::to_string(kMaxVmStack) + "; simplify or split it.");
    }

    site_to_local_pos_.assign(topo_.sites.size(), 0);
    for (const auto& sub : topo_.sublattices) {
        for (std::size_t pos = 0; pos < sub.site_indices.size(); ++pos) {
            site_to_local_pos_[sub.site_indices[pos]] = pos;
        }
    }

    // Pre-compile exact symbolic partial derivatives d(expr)/d(obs_m) for cb_decide() sensitivity
    const std::size_t n_obs = obs_.size();
    jacobian_programs_.resize(n_obs);
    for (std::size_t m = 0; m < n_obs; ++m) {
        auto sym = SymEngine::symbol(obs_[m].symbol_name);
        RCP<const Basic> d_ast = SymEngine::diff(ast, sym);
        try {
            compiler.compile(d_ast, jacobian_programs_[m]);
            if (max_stack_depth(jacobian_programs_[m]) > kMaxVmStack) throw std::invalid_argument("deep");
        } catch (const std::invalid_argument&) {
            // No closed-form derivative (e.g. abs leaves an unevaluated Derivative node). The
            // Jacobian only steers cb_decide, so fall back to unit sensitivity
            jacobian_programs_[m].clear();
            constants_.push_back(IvalFast(1.0, 1.0));
            jacobian_programs_[m].push_back({OpCode::PUSH_CONST, constants_.size() - 1, 0});
        }
    }
}

IvalFast SymIntervalGate::hull_for_mask(
    SpeciesMask mask, std::span<const double> species_contrib) noexcept {
    if (mask == 0) return IvalFast(0.0, 0.0);
    double lo = std::numeric_limits<double>::infinity();
    double hi = -std::numeric_limits<double>::infinity();
    SpeciesMask m = mask;
    while (m != 0) {
        const std::size_t s = min_species(m);
        const double v = species_contrib[s];
        lo = std::min(lo, v);
        hi = std::max(hi, v);
        m &= (m - 1ULL); // Clear lowest set bit
    }
    return IvalFast(lo, hi);
}

SublatticeHullCache SymIntervalGate::build_cache(std::span<const SpeciesMask> domains) const {
    SublatticeHullCache cache;
    build_cache_into(domains, cache);
    return cache;
}

void SymIntervalGate::build_cache_into(std::span<const SpeciesMask> domains, SublatticeHullCache& cache) const {
    RoundUpwardScope rounding;
    const std::size_t n_obs = obs_.size();
    cache.base_obs_values.resize(n_obs);
    cache.sum_excluding_pos.resize(n_obs);

    auto& site_hulls = cache.site_hulls;
    auto& prefix = cache.prefix;
    auto& suffix = cache.suffix;

    for (std::size_t m = 0; m < n_obs; ++m) {
        const auto& b = obs_[m];
        const auto& sub_sites = topo_.sublattices[b.sublattice_id].site_indices;
        const std::size_t k = sub_sites.size();

        site_hulls.resize(k);
        prefix.assign(k + 1, IvalFast(0.0, 0.0));
        suffix.assign(k + 1, IvalFast(0.0, 0.0));

        for (std::size_t pos = 0; pos < k; ++pos) {
            site_hulls[pos] = hull_for_mask(domains[sub_sites[pos]], b.species_contrib);
            prefix[pos + 1] = prefix[pos] + site_hulls[pos];
        }
        for (std::size_t pos = k; pos-- > 0;) {
            suffix[pos] = suffix[pos + 1] + site_hulls[pos];
        }

        cache.base_obs_values[m] = prefix[k] * b.scale_factor;
        cache.sum_excluding_pos[m].resize(k);
        for (std::size_t pos = 0; pos < k; ++pos) {
            // Exact outward-rounded sum of all sites != pos with zero interval subtraction!
            cache.sum_excluding_pos[m][pos] = prefix[pos] + suffix[pos + 1];
        }
    }
}

namespace {

constexpr double kInf = std::numeric_limits<double>::infinity();

IvalFast whole_line() noexcept { return IvalFast(-kInf, kInf); }

// Intersect with a function's known range (e.g. [-1, 1] for sin) after ulp widening.
// NaN bounds mean "undefined" (e.g. (-inf) - (-inf) from log(0) - log(0)): no claim. std::max and
// std::min would otherwise turn [NaN, NaN] into the full range [range_lo, range_hi]
IvalFast clamp_range(const IvalFast& v, double range_lo, double range_hi) noexcept {
    if (std::isnan(v.lower()) || std::isnan(v.upper())) return whole_line();
    return IvalFast(std::max(range_lo, v.lower()), std::min(range_hi, v.upper()));
}

} // namespace

// Domain convention for sqrt, log and real powers: if any part of the operand interval lies
// outside the real domain (or is NaN), that operation returns the whole line. Later operations
// treat it as an ordinary interval, so the gate makes no claim only if nothing narrows it again:
// abs, squaring and exp map the whole line to a half-line, so "abs(sqrt(m)) + 1" is rejected
// where m < 0 (sqrt undefined) as well as where it is defined. Verdicts still do not depend on
// the search path: every operation is inclusion-monotone (a leaf's enclosure lies inside any
// enclosing box's), so a box is pruned only if each of its leaves would be.
IvalFast SymIntervalGate::run_vm(
    const std::vector<BytecodeInst>& prog, std::span<const IvalFast> obs_vals) const noexcept {
    using namespace boost::numeric;
    if (!rounding_is_upward()) {
        // IvalFast arithmetic outside a RoundUpwardScope yields silently wrong bounds
        std::fputs("mat_sat_cas: interval VM entered without round-upward mode\n", stderr);
        std::abort();
    }
    std::array<IvalFast, kMaxVmStack> stack{};
    std::size_t sp = 0;

    for (const auto& inst : prog) {
        switch (inst.op) {
            case OpCode::PUSH_CONST: {
                stack[sp++] = constants_[inst.index];
                break;
            }
            case OpCode::PUSH_OBS:
                stack[sp++] = obs_vals[inst.index];
                break;
            case OpCode::ADD:
                stack[sp - 2] = stack[sp - 2] + stack[sp - 1]; --sp; break;
            case OpCode::SUB:
                stack[sp - 2] = stack[sp - 2] - stack[sp - 1]; --sp; break;
            case OpCode::MUL:
                stack[sp - 2] = stack[sp - 2] * stack[sp - 1]; --sp; break;
            case OpCode::DIV: {
                const IvalFast& denom = stack[sp - 1];
                if (in_zero(denom)) {
                    // Denominator touches 0: quotient is unbounded, so claim nothing
                    stack[sp - 2] = whole_line();
                } else {
                    stack[sp - 2] = stack[sp - 2] / denom;
                }
                --sp;
                break;
            }
            case OpCode::NEG:
                stack[sp - 1] = -stack[sp - 1]; break;
            case OpCode::SQUARE:
                stack[sp - 1] = square(stack[sp - 1]); break;
            case OpCode::POW_INT: {
                const IvalFast arg = stack[sp - 1];
                if (inst.int_param == 0) {  // x^0 = 1 wherever x is a real number
                    stack[sp - 1] = (std::isfinite(arg.lower()) && std::isfinite(arg.upper())) ? IvalFast(1.0, 1.0)
                                                                                               : whole_line();
                } else {
                    stack[sp - 1] = pow(arg, inst.int_param);
                }
                break;
            }
            case OpCode::SQRT: {
                const IvalFast arg = stack[sp - 1];
                stack[sp - 1] = (arg.lower() >= 0.0) ? sqrt(arg) : whole_line();
                break;
            }
            case OpCode::EXP:
                stack[sp - 1] = clamp_range(exp(stack[sp - 1]), 0.0, kInf); break;
            case OpCode::POW_REAL: {
                const IvalFast r = constants_[inst.index];
                const IvalFast base = stack[sp - 1];
                const double lo = base.lower();
                const double hi = base.upper();
                if (!(lo >= 0.0)) {
                    stack[sp - 1] = whole_line();
                    break;
                }
                // Base exactly 0 with r < 0: the limit 0^r = +inf is a real (violating) value
                if (r.upper() < 0.0 && hi == 0.0) {
                    stack[sp - 1] = IvalFast(kInf, kInf);
                    break;
                }
                if (!(r.lower() > 0.0 || r.upper() < 0.0)) { // Exponent enclosure straddles 0
                    stack[sp - 1] = whole_line();
                    break;
                }
                // Outward-rounded x^r at a single positive point (exp/log are ulp-widened)
                const auto pt_pow = [&r](double x) { return exp(r * log(IvalFast(x, x))); };
                double out_lo;
                double out_hi;
                if (r.lower() > 0.0) { // Increasing on [0, inf)
                    out_lo = (lo == 0.0) ? 0.0 : pt_pow(lo).lower();
                    out_hi = (hi == kInf) ? kInf : (hi == 0.0) ? 0.0 : pt_pow(hi).upper();
                } else {               // Decreasing on (0, inf), pole at 0
                    out_lo = (hi == kInf) ? 0.0 : pt_pow(hi).lower();
                    out_hi = (lo == 0.0) ? kInf : pt_pow(lo).upper();
                }
                stack[sp - 1] = (std::isnan(out_lo) || std::isnan(out_hi)) ? whole_line()
                                                                             : IvalFast(std::max(0.0, out_lo), out_hi);
                break;
            }
            case OpCode::LOG: {
                const IvalFast arg = stack[sp - 1];
                if (!(arg.lower() >= 0.0)) {
                    stack[sp - 1] = whole_line();
                } else if (arg.upper() == 0.0) {
                    // Exactly 0, where log -> -inf. Returning the whole line here would let
                    // c - log(frac) <= 0 accept frac == 0
                    stack[sp - 1] = IvalFast(-kInf, -kInf);
                } else if (arg.lower() == 0.0) {
                    // Touches 0: log -> -inf there, so the lower bound is -inf (no clamping)
                    stack[sp - 1] = IvalFast(-kInf, log(IvalFast(arg.upper(), arg.upper())).upper());
                } else {
                    stack[sp - 1] = log(arg);
                }
                break;
            }
            case OpCode::SIN:
                stack[sp - 1] = clamp_range(sin(stack[sp - 1]), -1.0, 1.0); break;
            case OpCode::COS:
                stack[sp - 1] = clamp_range(cos(stack[sp - 1]), -1.0, 1.0); break;
            case OpCode::ABS:
                stack[sp - 1] = abs(stack[sp - 1]); break;
        }
    }
    return (sp > 0) ? stack[0] : IvalFast(0.0, 0.0);
}

Ival SymIntervalGate::eval_cached(const SublatticeHullCache& cache) const noexcept {
    RoundUpwardScope rounding;
    return to_public(run_vm(program_, cache.base_obs_values));
}

Ival SymIntervalGate::eval_with_site_override(
    const SublatticeHullCache& cache,
    std::size_t site_idx,
    SpeciesMask override_mask) const noexcept {

    if (override_mask == 0) return Ival(1.0, 1.0); // Empty domain -> immediate violation (> 0)
    RoundUpwardScope rounding;

    const std::size_t site_sub = topo_.sites[site_idx].sublattice_id;
    const std::size_t local_pos = site_to_local_pos_[site_idx];

    std::array<IvalFast, kMaxGateObservables> overridden_obs{};
    const std::size_t n_obs = obs_.size();
    for (std::size_t m = 0; m < n_obs; ++m) {
        if (obs_[m].sublattice_id == site_sub) {
            const IvalFast single_hull = hull_for_mask(override_mask, obs_[m].species_contrib);
            overridden_obs[m] = (cache.sum_excluding_pos[m][local_pos] + single_hull) * obs_[m].scale_factor;
        } else {
            overridden_obs[m] = cache.base_obs_values[m];
        }
    }
    return to_public(run_vm(program_, std::span<const IvalFast>(overridden_obs.data(), n_obs)));
}

Ival SymIntervalGate::eval_direct(std::span<const SpeciesMask> domains) const noexcept {
    for (SpeciesMask m : domains) {
        if (m == 0) return Ival(1.0, 1.0);
    }
    RoundUpwardScope rounding;
    std::array<IvalFast, kMaxGateObservables> vals{};
    for (std::size_t m = 0; m < obs_.size(); ++m) {
        const auto& b = obs_[m];
        IvalFast acc(0.0, 0.0);
        for (std::size_t s_idx : topo_.sublattices[b.sublattice_id].site_indices) {
            acc += hull_for_mask(domains[s_idx], b.species_contrib);
        }
        vals[m] = acc * b.scale_factor;
    }
    return to_public(run_vm(program_, std::span<const IvalFast>(vals.data(), obs_.size())));
}

double SymIntervalGate::site_uncertainty_score(
    const SublatticeHullCache& cache, std::size_t site_idx, SpeciesMask mask) const noexcept {

    RoundUpwardScope rounding;
    const std::size_t site_sub = topo_.sites[site_idx].sublattice_id;
    std::array<IvalFast, kMaxGateObservables> mid_obs{};
    for (std::size_t m = 0; m < obs_.size(); ++m) {
        const double mid = boost::numeric::median(cache.base_obs_values[m]);
        mid_obs[m] = IvalFast(mid, mid);
    }

    double score = 0.0;
    const std::span<const IvalFast> mid_span(mid_obs.data(), obs_.size());
    for (std::size_t m = 0; m < obs_.size(); ++m) {
        if (obs_[m].sublattice_id != site_sub) continue;
        const IvalFast h = hull_for_mask(mask, obs_[m].species_contrib);
        const double spread = (h.upper() - h.lower()) * obs_[m].scale_factor.upper();
        if (spread <= 1e-12) continue;
        const IvalFast d_val = run_vm(jacobian_programs_[m], mid_span);
        const double d_med = boost::numeric::median(d_val);
        // An unbounded derivative enclosure (median NaN) must not poison the branching score
        score += (std::isfinite(d_med) ? std::abs(d_med) : 1.0) * spread;
    }
    return score;
}

} // namespace mat_sat_cas