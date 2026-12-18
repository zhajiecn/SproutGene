/*
 * General-purpose, standalone text interface to Primer3 seqtm().
 * Copyright (C) 2026 SproutGene contributors.
 * SPDX-License-Identifier: GPL-3.0-or-later
 *
 * This executable is free software under GNU GPL version 3 or later,
 * without any warranty. Its linked Primer3 sources retain their original
 * copyright notices and GPL-2.0-or-later terms. This entrypoint is NOT part
 * of the application's Python runtime and requires no application objects.
 */
#include <ctype.h>
#include <errno.h>
#include <limits.h>
#include <locale.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include "oligotm.h"

#define ENGINE_VERSION "2.6.1+sgcli1"
#define MAX_SEQUENCE 1048576u
#define MAX_LINE (MAX_SEQUENCE + 512u)
#define MAX_RECORD 2097152u
#define MAX_LINES 32u
#define FIELD_COUNT 14

static const char *keys[FIELD_COUNT] = {
    "PROTOCOL_VERSION", "REQUEST_ID", "SEQUENCE", "MV_CONC", "DV_CONC",
    "DNTP_CONC", "DNA_CONC", "DMSO_CONC", "DMSO_FACT", "FORMAMIDE_CONC",
    "ANNEALING_TEMP_C", "MAX_NN_LENGTH", "TM_METHOD", "SALT_CORRECTIONS_METHOD"
};

typedef struct {
    char *values[FIELD_COUNT];
    unsigned int seen;
    size_t bytes, lines;
    const char *error_code, *error;
} request;

static void set_error(request *r, const char *code, const char *message) {
    if (!r->error) { r->error_code = code; r->error = message; }
}

static void clear_request(request *r) {
    size_t i;
    for (i = 0; i < FIELD_COUNT; ++i) free(r->values[i]);
    memset(r, 0, sizeof(*r));
}

static int valid_id(const char *s) {
    size_t n = s ? strlen(s) : 0, i;
    if (n < 1 || n > 128) return 0;
    for (i = 0; i < n; ++i) {
        unsigned char c = (unsigned char)s[i];
        if (!((c >= 'A' && c <= 'Z') || (c >= 'a' && c <= 'z')
                || (c >= '0' && c <= '9') || c == '_' || c == '-'
                || c == '.' || c == ':')) return 0;
    }
    return 1;
}

static int parse_number(const char *s, double *out, int allow_negative) {
    char *end;
    if (!s || !*s || isspace((unsigned char)*s)) return 0;
    errno = 0;
    *out = strtod(s, &end);
    return errno != ERANGE && *end == '\0' && isfinite(*out)
        && (allow_negative || *out >= 0.0);
}

static int parse_threshold(const char *s, int *out) {
    char *end;
    long n;
    if (!s || !*s || isspace((unsigned char)*s)) return 0;
    errno = 0;
    n = strtol(s, &end, 10);
    if (errno || *end || n < 2 || n > INT_MAX) return 0;
    *out = (int)n;
    return 1;
}

static void prefix(const request *r) {
    printf("PROGRAM=primer3_seqtm\nPROTOCOL_VERSION=1\nENGINE_VERSION=%s\n", ENGINE_VERSION);
    printf("REQUEST_ID=%s\n", valid_id(r->values[1]) ? r->values[1] : "");
}

static void emit_error(const request *r) {
    prefix(r);
    printf("STATUS=error\nERROR_CODE=%s\nERROR=%s\n=\n", r->error_code, r->error);
    fflush(stdout);
}

static void process_record(request *r) {
    double numbers[8];
    int threshold = 60, method, salt_method;
    size_t i, n;
    tm_ret result;
    if (r->seen != ((1u << FIELD_COUNT) - 1u))
        set_error(r, "invalid_request", "All fourteen fields are required for every record");
    if (!r->error && strcmp(r->values[0], "1"))
        set_error(r, "invalid_protocol", "Unsupported protocol version");
    if (!r->error && !valid_id(r->values[1]))
        set_error(r, "invalid_request", "Invalid request ID");
    if (r->error) { emit_error(r); return; }
    n = strlen(r->values[2]);
    if (n < 2 || n > MAX_SEQUENCE)
        set_error(r, "invalid_request", "Sequence length must be 2..1048576 bases");
    for (i = 0; i < n && !r->error; ++i) {
        char c = (char)toupper((unsigned char)r->values[2][i]);
        if (c != 'A' && c != 'C' && c != 'G' && c != 'T')
            set_error(r, "invalid_request", "Sequence must contain only A C G T bases");
        r->values[2][i] = c;
    }
    for (i = 0; i < 8 && !r->error; ++i)
        if (!parse_number(r->values[3 + i], &numbers[i], i == 7))
            set_error(r, "invalid_request", "Invalid finite numeric parameter or negative concentration");
    if (!r->error && !parse_threshold(r->values[11], &threshold))
        set_error(r, "invalid_request", "MAX_NN_LENGTH must be an integer from 2 to INT_MAX");
    method = !strcmp(r->values[12], "breslauer") ? 0
        : !strcmp(r->values[12], "santalucia") ? 1 : -1;
    salt_method = !strcmp(r->values[13], "schildkraut") ? 0
        : !strcmp(r->values[13], "santalucia") ? 1
        : !strcmp(r->values[13], "owczarzy") ? 2 : -1;
    if (method < 0 || salt_method < 0)
        set_error(r, "invalid_request", "Unsupported thermodynamic or salt correction method");
    if (r->error) { emit_error(r); return; }
    result = seqtm(r->values[2], numbers[3], numbers[0], numbers[1], numbers[2],
        numbers[4], numbers[5], numbers[6], threshold,
        (tm_method_type)method, (salt_correction_type)salt_method, numbers[7]);
    if (!isfinite(result.Tm) || result.Tm == OLIGOTM_ERROR) {
        set_error(r, "calculation_error", "Primer3 returned an unavailable or nonfinite Tm");
        emit_error(r);
        return;
    }
    prefix(r);
    printf("STATUS=ok\nTM_CELSIUS=%.17g\nSEQUENCE_LENGTH=%lu\n", result.Tm, (unsigned long)n);
    printf("MODEL=%s\nMAX_NN_LENGTH=%d\nTM_METHOD=%s\nSALT_CORRECTIONS_METHOD=%s\n",
        n <= (size_t)threshold ? "nearest_neighbor" : "long_sequence",
        threshold, r->values[12], r->values[13]);
    if (isfinite(result.bound) && result.bound != OLIGOTM_ERROR)
        printf("BOUND_STATUS=available\nBOUND=%.17g\nBOUND_UNIT=percent\n", result.bound);
    else printf("BOUND_STATUS=not_calculated\n");
    printf("=\n");
    fflush(stdout);
}

/* Bounded portable reader: no POSIX getline dependency for Windows builds.
 * Oversized lines are drained without storing their unbounded contents. */
static int read_line(FILE *stream, char **buf, size_t *capacity, size_t *length,
                     int *oversized, int *nul) {
    int c, any = 0;
    *length = 0; *oversized = 0; *nul = 0;
    while ((c = fgetc(stream)) != EOF) {
        any = 1;
        if (c == '\n') break;
        if (c == 0) *nul = 1;
        if (*length >= MAX_LINE) { *oversized = 1; continue; }
        if (*length + 2 > *capacity) {
            size_t next = *capacity ? *capacity * 2 : 256;
            char *p;
            if (next > MAX_LINE + 2) next = MAX_LINE + 2;
            p = realloc(*buf, next);
            if (!p) return -1;
            *buf = p; *capacity = next;
        }
        (*buf)[(*length)++] = (char)c;
    }
    if (!any && c == EOF) return 0;
    if (*length && (*buf)[*length - 1] == '\r') --*length;
    if (!*buf) {
        *buf = malloc(256); *capacity = 256;
        if (!*buf) return -1;
    }
    (*buf)[*length] = '\0';
    return 1;
}

static void metadata(int capabilities) {
    printf("PROGRAM=primer3_seqtm\nPROTOCOL_VERSION=1\nENGINE_VERSION=%s\nUPSTREAM_VERSION=2.6.1\nCAPABILITIES=seqtm_v1\n", ENGINE_VERSION);
    if (capabilities) {
        size_t i;
        printf("PARAMETERS=");
        for (i = 0; i < FIELD_COUNT; ++i) printf("%s%s", i ? "," : "", keys[i]);
        printf("\nMAX_SEQUENCE_LENGTH=%u\nMAX_RECORD_BYTES=%u\nMAX_RECORD_LINES=%u\n",
            MAX_SEQUENCE, MAX_RECORD, MAX_LINES);
    }
    printf("=\n");
}

int main(int argc, char **argv) {
    char *line = NULL;
    size_t capacity = 0, length, i;
    int oversized, nul, rc, exit_code = 0;
    request r = {0};
    setlocale(LC_NUMERIC, "C");
    if (argc == 2 && (!strcmp(argv[1], "--about") || !strcmp(argv[1], "--capabilities"))) {
        metadata(!strcmp(argv[1], "--capabilities"));
        return ferror(stdout) ? 2 : 0;
    }
    if (argc != 1) {
        fprintf(stderr, "Usage: primer3_seqtm [--about|--capabilities]; requests on stdin\n");
        return 2;
    }
    while ((rc = read_line(stdin, &line, &capacity, &length, &oversized, &nul)) > 0) {
        char *sep;
        if (!oversized && !nul && !strcmp(line, "=")) {
            process_record(&r); clear_request(&r);
            if (ferror(stdout)) { exit_code = 2; break; }
            continue;
        }
        if (!length && !r.lines && !nul) continue;
        ++r.lines;
        if (r.bytes <= MAX_RECORD) r.bytes += length + 1;
        if (oversized || r.bytes > MAX_RECORD || r.lines > MAX_LINES)
            set_error(&r, "resource_limit", "Request exceeds bounded input limits");
        if (nul) set_error(&r, "invalid_request", "NUL bytes are forbidden");
        if (r.error) continue;
        sep = strchr(line, '=');
        if (!sep) { set_error(&r, "invalid_request", "Expected KEY=VALUE line"); continue; }
        *sep = '\0';
        for (i = 0; i < FIELD_COUNT; ++i) if (!strcmp(line, keys[i])) break;
        if (i == FIELD_COUNT) { set_error(&r, "invalid_request", "Unknown parameter"); continue; }
        if (r.seen & (1u << i)) { set_error(&r, "invalid_request", "Duplicate parameter"); continue; }
        r.values[i] = malloc(strlen(sep + 1) + 1);
        if (!r.values[i]) { set_error(&r, "resource_limit", "Allocation failed"); continue; }
        strcpy(r.values[i], sep + 1);
        r.seen |= 1u << i;
    }
    if (rc < 0 || ferror(stdin)) {
        set_error(&r, "io_error", "Input read failed"); emit_error(&r); exit_code = 2;
    } else if (r.lines && !exit_code) {
        set_error(&r, "incomplete_request", "Input ended before record terminator");
        emit_error(&r); exit_code = 2;
    }
    clear_request(&r); free(line);
    return exit_code || ferror(stdout) ? 2 : 0;
}
