/* SPDX-License-Identifier: GPL-3.0-or-later
 * nsCouette, translated from mod_inOut.f90 and mod_vars.f90.
 * Copyright (C) 2019 Marc Avila, Bjoern Hof, Jose Manuel Lopez, Markus Rampp,
 * Liang Shi, Alberto Vela-Martin, Daniel Feldmann.
 */
#include "control.h"

#include <cctype>
#include <cerrno>
#include <cinttypes>
#include <cmath>
#include <cstddef>
#include <cstdlib>
#include <cstring>
#include <type_traits>

namespace nscouette {

enum class ValueType { REAL, INTEGER, LOGICAL, STRING };
struct setting {
    const char *name;
    size_t offset, rows, cols;
    ValueType type;
};
struct namelist {
    const char *name;
    std::span<const setting> settings;
};

#define CONTROL(name, member, type, rows, cols) {name, offsetof(struct ns_control, member), rows, cols, type}
#define R(member) CONTROL(#member, member, ValueType::REAL, 1, 1)
#define GRID(member, type) CONTROL(#member, run.grid.member, type, 1, 1)
#define RUN(member, type) CONTROL(#member, run.member, type, 1, 1)
#define PROBE(member) CONTROL(#member, run.member, ValueType::REAL, NSCOUETTE_PROBE_COUNT, 1)
#define RESTART(member, type) {#member, offsetof(struct ns_restart, member), 1, 1, type}
#define GROUP(name) {"parameters_" #name, name}

static constexpr auto grid = std::to_array<setting>({
    GRID(m_r, ValueType::INTEGER), GRID(m_th, ValueType::INTEGER), GRID(m_z0, ValueType::INTEGER), GRID(k_th0, ValueType::REAL),
    GRID(k_z0, ValueType::REAL), GRID(eta, ValueType::REAL), GRID(alpha, ValueType::REAL),
});
static constexpr auto physics = std::to_array<setting>({
    R(re_i), R(re_o), R(gr), R(pr), RUN(gap, ValueType::REAL), RUN(gra, ValueType::REAL), RUN(nu, ValueType::REAL),
});
static constexpr auto timestep = std::to_array<setting>({
    RUN(numsteps, ValueType::INTEGER), RUN(init_dt, ValueType::REAL), RUN(variable_dt, ValueType::LOGICAL),
    RUN(maxdt, ValueType::REAL), RUN(courant, ValueType::REAL),
});
static constexpr auto output = std::to_array<setting>({
    RUN(dn_coeff, ValueType::INTEGER), RUN(dn_ke, ValueType::INTEGER), RUN(dn_vel, ValueType::INTEGER), RUN(dn_nu, ValueType::INTEGER),
    RUN(dn_hdf5, ValueType::INTEGER), RUN(print_time_screen, ValueType::INTEGER), CONTROL("fbase_ic", fbase_ic, ValueType::STRING, 1, 1),
    RUN(dn_prbs, ValueType::INTEGER), PROBE(prl_r), PROBE(prl_th), PROBE(prl_z),
});
static constexpr auto control = std::to_array<setting>({
    CONTROL("restart", restart, ValueType::INTEGER, 1, 1), CONTROL("runtime", runtime, ValueType::INTEGER, 1, 1),
});
static constexpr auto initialcondition = std::to_array<setting>({
    CONTROL("ic_tcbf", ic_tcbf, ValueType::LOGICAL, 1, 1), CONTROL("ic_temp", ic_temp, ValueType::LOGICAL, 1, 1),
    CONTROL("ic_pert", ic_pert, ValueType::LOGICAL, 1, 1), CONTROL("ic_p", ic_p, ValueType::REAL, NS_PERTURBATIONS, 3),
});
static constexpr auto restart = std::to_array<setting>({
    RESTART(i_time, ValueType::INTEGER), RESTART(time, ValueType::REAL), RESTART(dt, ValueType::REAL),
    RESTART(m_r_ifile, ValueType::INTEGER), RESTART(m_th_ifile, ValueType::INTEGER), RESTART(m_z_ifile, ValueType::INTEGER),
    RESTART(alpha_ifile, ValueType::REAL), RESTART(fbase_ic, ValueType::STRING),
});
static constexpr auto inputs = std::to_array<namelist>({
    GROUP(grid), GROUP(physics), GROUP(timestep), GROUP(output), GROUP(control), GROUP(initialcondition),
});
static constexpr struct namelist checkpoint = GROUP(restart);

enum { WORD = 256, QUOTED, BAD_TOKEN };
struct lexer {
    FILE *file;
    int token;
    std::array<char, 256> text{};
};

static bool same_word(const char *text, const char *lower)
{
    while (*text && *lower && tolower((unsigned char)*text) == *lower) {
        ++text;
        ++lower;
    }
    return *text == '\0' && *lower == '\0';
}

static void next_token(struct lexer *lexer)
{
    FILE *file = lexer->file;
    int c;
    do {
        c = fgetc(file);
        if (c == '!') {
            do c = fgetc(file); while (c != EOF && c != '\n');
        }
    } while (c != EOF && isspace((unsigned char)c));
    if (c == EOF || strchr("&$/=(),:*", c)) {
        lexer->token = c == 0 ? BAD_TOKEN : c;
        return;
    }

    size_t length = 0;
    if (c == '"' || c == '\'') {
        int quote = c;
        lexer->token = QUOTED;
        for (;;) {
            c = fgetc(file);
            if (c == quote) {
                c = fgetc(file);
                if (c != quote) {
                    if (c != EOF) ungetc(c, file);
                    break;
                }
            }
            if (c == EOF || c == 0 || length == lexer->text.size() - 1) {
                lexer->token = BAD_TOKEN;
                return;
            }
            lexer->text[length++] = (char)c;
        }
    } else {
        lexer->token = WORD;
        do {
            if (length == lexer->text.size() - 1) {
                lexer->token = BAD_TOKEN;
                return;
            }
            lexer->text[length++] = (char)c;
            c = fgetc(file);
        } while (c != EOF && !isspace((unsigned char)c) && !strchr("&$/=(),:*!\"'", c));
        if (c != EOF) ungetc(c, file);
    }
    lexer->text[length] = '\0';
}

static int parse_int(const char *text, int32_t *value)
{
    char *end;
    errno = 0;
    intmax_t n = strtoimax(text, &end, 10);
    if (end == text || *end != '\0' || errno == ERANGE || n < INT32_MIN || n > INT32_MAX) {
        return -1;
    }
    *value = (int32_t)n;
    return 0;
}

static_assert(std::is_standard_layout_v<ns_control>);
static_assert(std::is_standard_layout_v<ns_restart>);

template<class Byte>
static decltype(auto) real_at(Byte *value, const setting &entry, size_t index)
{
    using Scalar = std::conditional_t<std::is_const_v<Byte>, const double, double>;
    using ProbeValues = std::array<double, NSCOUETTE_PROBE_COUNT>;
    using Perturbations = std::array<std::array<double, NS_PERTURBATIONS>, 3>;
    if (entry.cols > 1) {
        using Array = std::conditional_t<std::is_const_v<Byte>, const Perturbations, Perturbations>;
        return (*reinterpret_cast<Array *>(value))[index / entry.rows][index % entry.rows];
    }
    if (entry.rows > 1) {
        using Array = std::conditional_t<std::is_const_v<Byte>, const ProbeValues, ProbeValues>;
        return (*reinterpret_cast<Array *>(value))[index];
    }
    return *reinterpret_cast<Scalar *>(value);
}

static int set_value(unsigned char *base, const struct setting *setting, size_t i,
                     int token, char *text)
{
    auto *value = base + setting->offset;
    if (token != WORD && (token != QUOTED || setting->type != ValueType::STRING)) {
        return -1;
    }
    switch (setting->type) {
    case ValueType::REAL: {
        char *d = strpbrk(text, "dD");
        if (d) *d = 'e';
        char *end;
        double x = strtod(text, &end);
        if (end == text || *end != '\0' || !std::isfinite(x)) return -1;
        real_at(value, *setting, i) = x;
        return 0;
    }
    case ValueType::INTEGER:
        return parse_int(text, (int32_t *)value + i);
    case ValueType::LOGICAL: {
        if (*text == '.') ++text;
        int initial = tolower((unsigned char)*text);
        if (initial != 't' && initial != 'f') return -1;
        ((bool *)value)[i] = initial == 't';
        return 0;
    }
    case ValueType::STRING: {
        size_t length = strlen(text);
        while (length && text[length - 1] == ' ') --length;
        if (length > NS_BASE_NAME || memchr(text, '\n', length)) return -1;
        auto &name = *reinterpret_cast<std::array<char, NS_BASE_NAME + 1> *>(value);
        memcpy(name.data(), text, length);
        name[length] = '\0';
        return 0;
    }
    }
    return -1;
}

/* Collect the column-major indices for a scalar, whole array, or section. */
static int select_indices(struct lexer *lexer, const struct setting *setting,
                          std::span<size_t> indices, size_t *count)
{
    std::array<size_t, 2> first{0, 0}, last{setting->rows - 1, setting->cols - 1};
    if (lexer->token == '(') {
        size_t dims = setting->cols > 1 ? 2 : 1;
        next_token(lexer);
        for (size_t d = 0; d < dims; ++d) {
            int32_t n;
            if (lexer->token == WORD) {
                if (parse_int(lexer->text.data(), &n) != 0 || n < 1 || (size_t)n > last[d] + 1) return -1;
                first[d] = (size_t)n - 1;
                next_token(lexer);
                if (lexer->token != ':') last[d] = first[d];
            }
            if (lexer->token == ':') {
                next_token(lexer);
                if (lexer->token == WORD) {
                    if (parse_int(lexer->text.data(), &n) != 0 || n < 1 || (size_t)n > last[d] + 1) return -1;
                    last[d] = (size_t)n - 1;
                    next_token(lexer);
                }
            }
            if (lexer->token != (d + 1 < dims ? ',' : ')')) return -1;
            next_token(lexer);
        }
    }
    *count = 0;
    for (size_t col = first[1]; col <= last[1]; ++col) {
        for (size_t row = first[0]; row <= last[0]; ++row) {
            indices[(*count)++] = row + setting->rows * col;
        }
    }
    return *count ? 0 : -1;
}

static int read_group(FILE *file, const struct namelist *group, void *target)
{
    struct lexer lexer = {.file = file, .token = 0};
    next_token(&lexer);
    if (lexer.token != '&' && lexer.token != '$') return -1;
    next_token(&lexer);
    if (lexer.token != WORD || !same_word(lexer.text.data(), group->name)) return -1;
    next_token(&lexer);

    while (lexer.token == WORD) {
        const struct setting *s = nullptr;
        for (size_t i = 0; i < group->settings.size(); ++i) {
            if (same_word(lexer.text.data(), group->settings[i].name)) {
                s = &group->settings[i];
                break;
            }
        }
        if (!s) return -1;
        next_token(&lexer);
        std::array<size_t, 3 * NS_PERTURBATIONS> indices;
        size_t count;
        if (select_indices(&lexer, s, indices, &count) != 0 || lexer.token != '=') return -1;
        next_token(&lexer);
        for (size_t i = 0; i < count;) {
            if (lexer.token == '/' || lexer.token == '&' || lexer.token == '$') break;
            if (lexer.token == ',') {
                ++i;
                next_token(&lexer);
                continue;
            }
            std::array<char, 256> text;
            strcpy(text.data(), lexer.text.data());
            int token = lexer.token;
            if (token != WORD && token != QUOTED) return -1;
            if (token == WORD && s->type != ValueType::STRING && isalpha((unsigned char)text[0]) &&
                s->type != ValueType::LOGICAL) break;
            next_token(&lexer);
            int32_t repeat = 1;
            if (lexer.token == '*') {
                if (token != WORD || parse_int(text.data(), &repeat) != 0 ||
                    repeat < 1 || (size_t)repeat > count - i) return -1;
                next_token(&lexer);
                if (lexer.token == ',' || lexer.token == '/') {
                    i += (size_t)repeat;
                    if (lexer.token == ',') next_token(&lexer);
                    continue;
                }
                token = lexer.token;
                strcpy(text.data(), lexer.text.data());
                next_token(&lexer);
            }
            for (int32_t j = 0; j < repeat; ++j) {
                if (set_value(static_cast<unsigned char *>(target), s, indices[i++], token, text.data()) != 0) return -1;
            }
            if (lexer.token == ',') next_token(&lexer);
        }
    }
    if (lexer.token == '&' || lexer.token == '$') {
        next_token(&lexer);
        return lexer.token == WORD && same_word(lexer.text.data(), "end") ? 0 : -1;
    }
    return lexer.token == '/' && !ferror(file) ? 0 : -1;
}

static int write_group(FILE *out, const struct namelist *group, const unsigned char *base)
{
    fprintf(out, "&%s\n", group->name);
    for (size_t j = 0; j < group->settings.size(); ++j) {
        const struct setting *s = &group->settings[j];
        const auto *value = base + s->offset;
        fprintf(out, " %s=", s->name);
        for (size_t i = 0; i < s->rows * s->cols; ++i) {
            switch (s->type) {
            case ValueType::REAL: fprintf(out, "%.17g,", real_at(value, *s, i)); break;
            case ValueType::INTEGER: fprintf(out, "%" PRId32 ",", ((const int32_t *)value)[i]); break;
            case ValueType::LOGICAL: fprintf(out, "%c,", ((const bool *)value)[i] ? 'T' : 'F'); break;
            case ValueType::STRING:
                fputc('"', out);
                for (char c : *reinterpret_cast<const std::array<char, NS_BASE_NAME + 1> *>(value)) {
                    if (c == '\0') break;
                    if (c == '"') fputc('"', out);
                    fputc(c, out);
                }
                fputs("\",", out);
                break;
            }
        }
        fputc('\n', out);
    }
    fputs(" /\n", out);
    return ferror(out) ? -1 : 0;
}

int ns_read_control(FILE *in, struct ns_control &config)
{
    config = {};
    config.run = nscouette_defaults;
    config.runtime = 86400;
    config.ic_tcbf = config.ic_pert = true;
    config.fbase_ic = {"DNS1"};
    for (size_t i = 0; i < inputs.size(); ++i) {
        if (read_group(in, &inputs[i], &config) != 0) {
            fprintf(stderr, "Invalid namelist %s\n", inputs[i].name);
            return -1;
        }
    }
    config.gr = config.pr = 0.0;
    return 0;
}

int ns_write_control(FILE *out, const struct ns_control &config)
{
    for (size_t i = 0; i < inputs.size(); ++i) {
        if (write_group(out, &inputs[i], reinterpret_cast<const unsigned char *>(&config)) != 0) return -1;
    }
    return 0;
}

int ns_read_restart(FILE *in, struct ns_restart &record)
{
    record = {};
    return read_group(in, &checkpoint, &record);
}

int ns_write_restart(FILE *out, const struct ns_restart &record)
{
    return write_group(out, &checkpoint, reinterpret_cast<const unsigned char *>(&record));
}

} // namespace nscouette
