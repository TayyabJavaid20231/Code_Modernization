/* SPDX-License-Identifier: GPL-3.0-or-later
 * nsCouette, translated from mod_inOut.f90 and mod_vars.f90.
 * Copyright (C) 2019 Marc Avila, Bjoern Hof, Jose Manuel Lopez, Markus Rampp,
 * Liang Shi, Alberto Vela-Martin, Daniel Feldmann.
 */
#include "control.h"

#include <ctype.h>
#include <errno.h>
#include <inttypes.h>
#include <math.h>
#include <stddef.h>
#include <stdlib.h>
#include <string.h>

enum value_type { REAL, INTEGER, LOGICAL, STRING };
struct setting {
    const char *name;
    size_t offset, rows, cols;
    enum value_type type;
};
struct namelist {
    const char *name;
    const struct setting *settings;
    size_t count;
};

#define CONTROL(name, member, type, rows, cols) {name, offsetof(struct ns_control, member), rows, cols, type}
#define R(member) CONTROL(#member, member, REAL, 1, 1)
#define GRID(member, type) CONTROL(#member, run.grid.member, type, 1, 1)
#define RUN(member, type) CONTROL(#member, run.member, type, 1, 1)
#define PROBE(member) CONTROL(#member, run.member, REAL, NSCOUETTE_PROBE_COUNT, 1)
#define RESTART(member, type) {#member, offsetof(struct ns_restart, member), 1, 1, type}
#define GROUP(name) {"parameters_" #name, name, sizeof(name) / sizeof(*name)}

static const struct setting grid[] = {
    GRID(m_r, INTEGER), GRID(m_th, INTEGER), GRID(m_z0, INTEGER), GRID(k_th0, REAL),
    GRID(k_z0, REAL), GRID(eta, REAL), GRID(alpha, REAL),
};
static const struct setting physics[] = {
    R(re_i), R(re_o), R(gr), R(pr), RUN(gap, REAL), RUN(gra, REAL), RUN(nu, REAL),
};
static const struct setting timestep[] = {
    RUN(numsteps, INTEGER), RUN(init_dt, REAL), RUN(variable_dt, LOGICAL),
    RUN(maxdt, REAL), RUN(courant, REAL),
};
static const struct setting output[] = {
    RUN(dn_coeff, INTEGER), RUN(dn_ke, INTEGER), RUN(dn_vel, INTEGER), RUN(dn_nu, INTEGER),
    RUN(dn_hdf5, INTEGER), RUN(print_time_screen, INTEGER), CONTROL("fbase_ic", fbase_ic, STRING, 1, 1),
    RUN(dn_prbs, INTEGER), PROBE(prl_r), PROBE(prl_th), PROBE(prl_z),
};
static const struct setting control[] = {
    CONTROL("restart", restart, INTEGER, 1, 1), CONTROL("runtime", runtime, INTEGER, 1, 1),
};
static const struct setting initialcondition[] = {
    CONTROL("ic_tcbf", ic_tcbf, LOGICAL, 1, 1), CONTROL("ic_temp", ic_temp, LOGICAL, 1, 1),
    CONTROL("ic_pert", ic_pert, LOGICAL, 1, 1), CONTROL("ic_p", ic_p, REAL, NS_PERTURBATIONS, 3),
};
static const struct setting restart[] = {
    RESTART(i_time, INTEGER), RESTART(time, REAL), RESTART(dt, REAL),
    RESTART(m_r_ifile, INTEGER), RESTART(m_th_ifile, INTEGER), RESTART(m_z_ifile, INTEGER),
    RESTART(alpha_ifile, REAL), RESTART(fbase_ic, STRING),
};
static const struct namelist inputs[] = {
    GROUP(grid), GROUP(physics), GROUP(timestep), GROUP(output), GROUP(control), GROUP(initialcondition),
};
static const struct namelist checkpoint = GROUP(restart);

enum { WORD = 256, QUOTED, BAD_TOKEN };
struct lexer {
    FILE *file;
    int token;
    char text[256];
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
            if (c == EOF || c == 0 || length == sizeof(lexer->text) - 1) {
                lexer->token = BAD_TOKEN;
                return;
            }
            lexer->text[length++] = (char)c;
        }
    } else {
        lexer->token = WORD;
        do {
            if (length == sizeof(lexer->text) - 1) {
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

static int set_value(unsigned char *base, const struct setting *setting, size_t i,
                     int token, char *text)
{
    void *value = base + setting->offset;
    if (token != WORD && (token != QUOTED || setting->type != STRING)) {
        return -1;
    }
    switch (setting->type) {
    case REAL: {
        char *d = strpbrk(text, "dD");
        if (d) *d = 'e';
        char *end;
        double x = strtod(text, &end);
        if (end == text || *end != '\0' || !isfinite(x)) return -1;
        ((double *)value)[i] = x;
        return 0;
    }
    case INTEGER:
        return parse_int(text, (int32_t *)value + i);
    case LOGICAL:
        if (*text == '.') ++text;
        int initial = tolower((unsigned char)*text);
        if (initial != 't' && initial != 'f') return -1;
        ((bool *)value)[i] = initial == 't';
        return 0;
    case STRING: {
        size_t length = strlen(text);
        while (length && text[length - 1] == ' ') --length;
        if (length > NS_BASE_NAME || memchr(text, '\n', length)) return -1;
        memcpy(value, text, length);
        ((char *)value)[length] = '\0';
        return 0;
    }
    }
    return -1;
}

/* Collect the column-major indices for a scalar, whole array, or section. */
static int select_indices(struct lexer *lexer, const struct setting *setting,
                          size_t *indices, size_t *count)
{
    size_t first[] = {0, 0}, last[] = {setting->rows - 1, setting->cols - 1};
    if (lexer->token == '(') {
        size_t dims = setting->cols > 1 ? 2 : 1;
        next_token(lexer);
        for (size_t d = 0; d < dims; ++d) {
            int32_t n;
            if (lexer->token == WORD) {
                if (parse_int(lexer->text, &n) != 0 || n < 1 || (size_t)n > last[d] + 1) return -1;
                first[d] = (size_t)n - 1;
                next_token(lexer);
                if (lexer->token != ':') last[d] = first[d];
            }
            if (lexer->token == ':') {
                next_token(lexer);
                if (lexer->token == WORD) {
                    if (parse_int(lexer->text, &n) != 0 || n < 1 || (size_t)n > last[d] + 1) return -1;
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
    struct lexer lexer = {.file = file};
    next_token(&lexer);
    if (lexer.token != '&' && lexer.token != '$') return -1;
    next_token(&lexer);
    if (lexer.token != WORD || !same_word(lexer.text, group->name)) return -1;
    next_token(&lexer);

    while (lexer.token == WORD) {
        const struct setting *s = NULL;
        for (size_t i = 0; i < group->count; ++i) {
            if (same_word(lexer.text, group->settings[i].name)) {
                s = &group->settings[i];
                break;
            }
        }
        if (!s) return -1;
        next_token(&lexer);
        size_t indices[3 * NS_PERTURBATIONS], count;
        if (select_indices(&lexer, s, indices, &count) != 0 || lexer.token != '=') return -1;
        next_token(&lexer);
        for (size_t i = 0; i < count;) {
            if (lexer.token == '/' || lexer.token == '&' || lexer.token == '$') break;
            if (lexer.token == ',') {
                ++i;
                next_token(&lexer);
                continue;
            }
            char text[sizeof(lexer.text)];
            strcpy(text, lexer.text);
            int token = lexer.token;
            if (token != WORD && token != QUOTED) return -1;
            if (token == WORD && s->type != STRING && isalpha((unsigned char)text[0]) &&
                s->type != LOGICAL) break;
            next_token(&lexer);
            int32_t repeat = 1;
            if (lexer.token == '*') {
                if (token != WORD || parse_int(text, &repeat) != 0 ||
                    repeat < 1 || (size_t)repeat > count - i) return -1;
                next_token(&lexer);
                if (lexer.token == ',' || lexer.token == '/') {
                    i += (size_t)repeat;
                    if (lexer.token == ',') next_token(&lexer);
                    continue;
                }
                token = lexer.token;
                strcpy(text, lexer.text);
                next_token(&lexer);
            }
            for (int32_t j = 0; j < repeat; ++j) {
                if (set_value(target, s, indices[i++], token, text) != 0) return -1;
            }
            if (lexer.token == ',') next_token(&lexer);
        }
    }
    if (lexer.token == '&' || lexer.token == '$') {
        next_token(&lexer);
        return lexer.token == WORD && same_word(lexer.text, "end") ? 0 : -1;
    }
    return lexer.token == '/' && !ferror(file) ? 0 : -1;
}

static int write_group(FILE *out, const struct namelist *group, const unsigned char *base)
{
    fprintf(out, "&%s\n", group->name);
    for (size_t j = 0; j < group->count; ++j) {
        const struct setting *s = &group->settings[j];
        const void *value = base + s->offset;
        fprintf(out, " %s=", s->name);
        for (size_t i = 0; i < s->rows * s->cols; ++i) {
            switch (s->type) {
            case REAL: fprintf(out, "%.17g,", ((const double *)value)[i]); break;
            case INTEGER: fprintf(out, "%" PRId32 ",", ((const int32_t *)value)[i]); break;
            case LOGICAL: fprintf(out, "%c,", ((const bool *)value)[i] ? 'T' : 'F'); break;
            case STRING:
                fputc('"', out);
                for (const char *c = value; *c; ++c) {
                    if (*c == '"') fputc('"', out);
                    fputc(*c, out);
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

int ns_read_control(FILE *in, struct ns_control *config)
{
    *config = (struct ns_control){.run = nscouette_defaults, .runtime = 86400,
        .ic_tcbf = true, .ic_pert = true, .fbase_ic = "DNS1"};
    for (size_t i = 0; i < sizeof(inputs) / sizeof(*inputs); ++i) {
        if (read_group(in, &inputs[i], config) != 0) {
            fprintf(stderr, "Invalid namelist %s\n", inputs[i].name);
            return -1;
        }
    }
    config->gr = config->pr = 0.0;
    return 0;
}

int ns_write_control(FILE *out, const struct ns_control *config)
{
    for (size_t i = 0; i < sizeof(inputs) / sizeof(*inputs); ++i) {
        if (write_group(out, &inputs[i], (const unsigned char *)config) != 0) return -1;
    }
    return 0;
}

int ns_read_restart(FILE *in, struct ns_restart *record)
{
    *record = (struct ns_restart){0};
    return read_group(in, &checkpoint, record);
}

int ns_write_restart(FILE *out, const struct ns_restart *record)
{
    return write_group(out, &checkpoint, (const unsigned char *)record);
}
