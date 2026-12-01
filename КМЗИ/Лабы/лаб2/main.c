#define _POSIX_C_SOURCE 199309L

#include "bigmath.h"

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

/* ------------------------------------------------------------------ */
/* Вспомогательные функции                                            */
/* ------------------------------------------------------------------ */

static int print_value(const char *label, const BigInt *value)
{
    char *text;

    if (value == NULL) {
        printf("%s<none>\n", label);
        return 0;
    }
    text = bigint_to_hex(value);
    if (text == NULL) {
        fprintf(stderr, "Failed to format %s.\n", label);
        return 0;
    }
    if (printf("%s%s\n", label, text) < 0) {
        free(text);
        return 0;
    }
    free(text);
    return 1;
}

/* Создать число из повторяющегося шестнадцатеричного шаблона. */
static BigInt *repeat_hex(const char *pattern, size_t chars)
{
    size_t pattern_len = strlen(pattern);
    char *buffer = malloc(chars + 1u);
    BigInt *value;
    size_t i;

    if (buffer == NULL) {
        return NULL;
    }
    for (i = 0u; i < chars; ++i) {
        buffer[i] = pattern[i % pattern_len];
    }
    buffer[chars] = '\0';
    value = bigint_from_hex(buffer);
    free(buffer);
    return value;
}

static double now_ms(void)
{
    struct timespec ts;
    clock_gettime(CLOCK_MONOTONIC, &ts);
    return (double)ts.tv_sec * 1000.0 + (double)ts.tv_nsec / 1000000.0;
}

static BigInt *parse_number(const char *text)
{
    if (text[0] == '0' && (text[1] == 'x' || text[1] == 'X')) {
        return bigint_from_hex(text + 2);
    }
    return bigint_from_dec(text);
}

static int write_value(FILE *out, const char *label, const BigInt *value)
{
    char *text;
    int ok;

    if (out == NULL || value == NULL) {
        return 0;
    }
    text = bigint_to_hex(value);
    if (text == NULL) {
        return 0;
    }
    ok = fprintf(out, "%s%s\n", label, text) > 0;
    free(text);
    return ok;
}

/* ------------------------------------------------------------------ */
/* Демонстрация корректности                                          */
/* ------------------------------------------------------------------ */

static int demo_vectors(void)
{
    const char *bases[] = {"2", "3", "12345678901234567890"};
    const char *exps[] = {"10", "200", "12345"};
    const char *mods[] = {"1009", "10007", "1000000007"};
    int ok = 1;
    size_t i;

    puts("Проверка на контрольных примерах:");
    for (i = 0u; i < sizeof(bases) / sizeof(bases[0]); ++i) {
        BigInt *base = bigint_from_dec(bases[i]);
        BigInt *exp = bigint_from_dec(exps[i]);
        BigInt *mod = bigint_from_dec(mods[i]);
        BigInt *ordinary = NULL;
        BigInt *mont = NULL;
        MontgomeryCtx *ctx = NULL;

        if (base == NULL || exp == NULL || mod == NULL) {
            ok = 0;
            bigint_free(base);
            bigint_free(exp);
            bigint_free(mod);
            continue;
        }
        ordinary = mod_exp(base, exp, mod);
        ctx = montgomery_init(mod);
        if (ctx != NULL) {
            mont = montgomery_exp(ctx, base, exp);
        }
        printf("  %s^%s mod %s = ", bases[i], exps[i], mods[i]);
        if (ordinary == NULL || mont == NULL ||
            bigint_cmp(ordinary, mont) != 0) {
            puts("ошибка");
            ok = 0;
        } else {
            char *text = bigint_to_hex(ordinary);
            printf("%s (оба метода совпали)\n", text == NULL ? "?" : text);
            free(text);
        }
        bigint_free(base);
        bigint_free(exp);
        bigint_free(mod);
        bigint_free(ordinary);
        bigint_free(mont);
        montgomery_free(ctx);
    }
    return ok;
}

static int demo_montgomery_mul(void)
{
    BigInt *mod = bigint_from_dec("1000000007");
    BigInt *a = bigint_from_dec("123456789");
    BigInt *b = bigint_from_dec("987654321");
    BigInt *product = NULL;
    BigInt *reduced = NULL;
    BigInt *a_mont = NULL;
    BigInt *b_mont = NULL;
    BigInt *c_mont = NULL;
    BigInt *from_mont = NULL;
    MontgomeryCtx *ctx = NULL;
    int ok = 0;

    if (mod == NULL || a == NULL || b == NULL) {
        goto cleanup;
    }
    product = bigint_mul_naive(a, b);
    reduced = product == NULL ? NULL : bigint_mod_naive(product, mod);
    ctx = montgomery_init(mod);
    if (ctx == NULL || reduced == NULL) {
        goto cleanup;
    }
    a_mont = montgomery_to_mont(ctx, a);
    b_mont = montgomery_to_mont(ctx, b);
    if (a_mont == NULL || b_mont == NULL) {
        goto cleanup;
    }
    c_mont = montgomery_mul(ctx, a_mont, b_mont);
    from_mont = c_mont == NULL ? NULL : montgomery_from_mont(ctx, c_mont);
    if (from_mont == NULL) {
        goto cleanup;
    }

    puts("\nУмножение по Монтгомери (модуль 1000000007):");
    print_value("  a        = ", a);
    print_value("  b        = ", b);
    print_value("  a*b mod N (обычное умножение) = ", reduced);
    print_value("  aR mod N = ", a_mont);
    print_value("  bR mod N = ", b_mont);
    print_value("  результат после обратного преобразования = ", from_mont);
    ok = bigint_cmp(reduced, from_mont) == 0;
    puts(ok ? "  результаты совпали" : "  результаты не совпали");
    if (!ok) {
        ok = 0;
    }

cleanup:
    bigint_free(mod);
    bigint_free(a);
    bigint_free(b);
    bigint_free(product);
    bigint_free(reduced);
    bigint_free(a_mont);
    bigint_free(b_mont);
    bigint_free(c_mont);
    bigint_free(from_mont);
    montgomery_free(ctx);
    return ok;
}

static int demo_errors(void)
{
    BigInt *even = bigint_from_dec("1000");
    BigInt *one = bigint_from_dec("1");
    MontgomeryCtx *ctx_even;
    MontgomeryCtx *ctx_one;
    int ok;

    if (even == NULL || one == NULL) {
        bigint_free(even);
        bigint_free(one);
        return 0;
    }
    ctx_even = montgomery_init(even);
    ctx_one = montgomery_init(one);
    ok = ctx_even == NULL && ctx_one == NULL;
    printf("\nПроверка отказов инициализации Монтгомери:\n");
    printf("  чётный модуль 1000 : %s\n",
           ctx_even == NULL ? "отклонён (корректно)" : "принят (ошибка)");
    printf("  модуль 1           : %s\n",
           ctx_one == NULL ? "отклонён (корректно)" : "принят (ошибка)");
    montgomery_free(ctx_even);
    montgomery_free(ctx_one);
    bigint_free(even);
    bigint_free(one);
    return ok;
}

/* ------------------------------------------------------------------ */
/* Сравнительная статистика                                           */
/* ------------------------------------------------------------------ */

static int benchmark(FILE *csv)
{
    const size_t sizes[] = {64u, 128u, 256u, 512u, 768u, 1024u};
    const unsigned repeats = 3u;
    size_t s;

    puts("\nСравнение времени возведения в степень (экспонента из одних единиц):");
    puts("  размер | обычный, мс | Монтгомери, мс | ускорение | init, мс");
    if (csv != NULL) {
        fputs("size,ordinary_ms,montgomery_ms,init_ms\n", csv);
    }
    for (s = 0u; s < sizeof(sizes) / sizeof(sizes[0]); ++s) {
        size_t chars = sizes[s] / 4u;
        BigInt *mod = repeat_hex("f", chars);
        BigInt *base = repeat_hex("a5", chars);
        BigInt *exp = repeat_hex("f", chars);
        double best_ordinary = 1e30;
        double best_montgomery = 1e30;
        double init_ms = 0.0;
        unsigned r;
        int match = 1;

        if (mod == NULL || base == NULL || exp == NULL) {
            bigint_free(mod);
            bigint_free(base);
            bigint_free(exp);
            return 0;
        }
        for (r = 0u; r < repeats; ++r) {
            BigInt *result;
            double t0 = now_ms();
            result = mod_exp(base, exp, mod);
            double elapsed = now_ms() - t0;
            bigint_free(result);
            if (elapsed < best_ordinary) {
                best_ordinary = elapsed;
            }
        }
        for (r = 0u; r < repeats; ++r) {
            MontgomeryCtx *ctx;
            BigInt *ordinary;
            BigInt *mont;
            double t0;
            double elapsed;

            t0 = now_ms();
            ctx = montgomery_init(mod);
            elapsed = now_ms() - t0;
            if (r == 0u || elapsed < init_ms) {
                init_ms = elapsed;
            }
            ordinary = mod_exp(base, exp, mod);
            t0 = now_ms();
            mont = ctx == NULL ? NULL : montgomery_exp(ctx, base, exp);
            elapsed = now_ms() - t0;
            if (elapsed < best_montgomery) {
                best_montgomery = elapsed;
            }
            if (ordinary == NULL || mont == NULL ||
                bigint_cmp(ordinary, mont) != 0) {
                match = 0;
            }
            bigint_free(ordinary);
            bigint_free(mont);
            montgomery_free(ctx);
        }
        printf("  %4zu бит | %10.3f | %14.3f | %8.2f | %7.3f\n", sizes[s],
               best_ordinary, best_montgomery, best_ordinary / best_montgomery,
               init_ms);
        if (csv != NULL) {
            fprintf(csv, "%zu,%.3f,%.3f,%.3f\n", sizes[s], best_ordinary,
                    best_montgomery, init_ms);
        }
        if (!match) {
            fputs("  ОШИБКА: результаты методов не совпали\n", stderr);
            bigint_free(mod);
            bigint_free(base);
            bigint_free(exp);
            return 0;
        }
        bigint_free(mod);
        bigint_free(base);
        bigint_free(exp);
    }
    return 1;
}

/* ------------------------------------------------------------------ */
/* Режим командной строки                                             */
/* ------------------------------------------------------------------ */

static int run_cli(const char *base_text, const char *exp_text,
                   const char *mod_text, const char *out_path)
{
    BigInt *base = parse_number(base_text);
    BigInt *exp = parse_number(exp_text);
    BigInt *mod = parse_number(mod_text);
    BigInt *ordinary = NULL;
    BigInt *mont = NULL;
    MontgomeryCtx *ctx = NULL;
    FILE *out = stdout;
    int ok = 0;

    if (base == NULL || exp == NULL || mod == NULL) {
        fputs("Не удалось разобрать аргументы (нужны десятичные числа или 0x...).\n",
              stderr);
        goto cleanup;
    }
    if (out_path != NULL) {
        out = fopen(out_path, "w");
        if (out == NULL) {
            perror("Не удалось открыть выходной файл");
            goto cleanup;
        }
    }
    ordinary = mod_exp(base, exp, mod);
    ctx = montgomery_init(mod);
    mont = ctx == NULL ? NULL : montgomery_exp(ctx, base, exp);
    if (ordinary == NULL || mont == NULL) {
        fputs("Возведение в степень не удалось (проверьте модуль).\n", stderr);
        goto cleanup;
    }
    if (!write_value(out, "mod_exp      = ", ordinary) ||
        !write_value(out, "Монтгомери   = ", mont)) {
        fputs("Ошибка записи результата.\n", stderr);
        goto cleanup;
    }
    if (bigint_cmp(ordinary, mont) != 0) {
        fputs("Результаты методов различаются.\n", stderr);
        goto cleanup;
    }
    ok = 1;

cleanup:
    if (out != NULL && out != stdout) {
        fclose(out);
    }
    bigint_free(base);
    bigint_free(exp);
    bigint_free(mod);
    bigint_free(ordinary);
    bigint_free(mont);
    montgomery_free(ctx);
    return ok ? 0 : 1;
}

int main(int argc, char **argv)
{
    int ok = 1;

    if (argc == 4 || argc == 6) {
        const char *out_path = NULL;
        if (argc == 6) {
            if (strcmp(argv[4], "--out") != 0) {
                fputs("Использование: lab2 <base> <exp> <mod> [--out файл]\n",
                      stderr);
                return 1;
            }
            out_path = argv[5];
        }
        return run_cli(argv[1], argv[2], argv[3], out_path);
    }
    if (argc == 3 && strcmp(argv[1], "--csv") == 0) {
        FILE *csv = fopen(argv[2], "w");
        if (csv == NULL) {
            perror("Не удалось открыть CSV-файл");
            return 1;
        }
        puts("Лабораторная работа 2: быстрые операции в модульной арифметике\n");
        ok = demo_vectors() && ok;
        ok = demo_montgomery_mul() && ok;
        ok = demo_errors() && ok;
        ok = benchmark(csv) && ok;
        fclose(csv);
        puts(ok ? "\nВсе проверки пройдены." : "\nОбнаружены ошибки.");
        return ok ? 0 : 1;
    }
    if (argc != 1) {
        fputs("Использование: lab2 [<base> <exp> <mod> [--out файл]] | --csv файл\n",
              stderr);
        return 1;
    }

    puts("Лабораторная работа 2: быстрые операции в модульной арифметике\n");
    ok = demo_vectors() && ok;
    ok = demo_montgomery_mul() && ok;
    ok = demo_errors() && ok;
    ok = benchmark(NULL) && ok;
    puts(ok ? "\nВсе проверки пройдены." : "\nОбнаружены ошибки.");
    return ok ? 0 : 1;
}
