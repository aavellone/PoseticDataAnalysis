/**
 * @file py_error_message.h
 * @brief Pulizia dei messaggi di errore C++ prima di mostrarli all'utente Python.
 *
 * @details Applica la stessa regola di `.clean_cpp_error()` del package R
 * (R/R/00package-exports.R), cosi' i due package mostrano lo stesso testo:
 *
 *  1. si toglie il prefisso con la posizione nel sorgente che MyException
 *     antepone al messaggio, "<file>.<ext>:<riga>: "
 *     (es. "src/core/poset.cpp:1483: POSets are not disjoint! ..."). Il prefisso
 *     e' riconosciuto dall'estensione del sorgente seguita dal numero di riga,
 *     quindi funziona anche con percorsi che contengono ':' (unita' Windows);
 *     non puo' contenere spazi: se non e' riconosciuto il messaggio resta intero;
 *  2. si toglie, una sola volta, l'eventuale etichetta interna iniziale: un
 *     identificatore C++ (anche qualificato con '::'), con " error"/" Error"
 *     opzionale, seguito da ':' o ' -' e da almeno uno spazio
 *     (es. "POSet Error: ", "Intersection error: ", "LEGBubleyDyer: ");
 *  3. si tolgono gli spazi iniziali e finali. Se non resta nulla si restituisce
 *     il messaggio originale (ripulito dagli spazi).
 *
 * Il testo vero del messaggio non viene mai toccato: per esempio
 * "...comparability x:1 <= x:2" resta intero.
 *
 * Header indipendente da <Python.h>, quindi testabile da solo. Nessuna regex:
 * scansione lineare del messaggio.
 */

#pragma once

#include <cstddef>
#include <string>
#include <string_view>

namespace py_error_message {

[[nodiscard]] constexpr bool IsSpace(char c) noexcept {
    return c == ' ' || c == '\t' || c == '\n' || c == '\r' || c == '\f' || c == '\v';
}

[[nodiscard]] constexpr bool IsIdentStart(char c) noexcept {
    return (c >= 'A' && c <= 'Z') || (c >= 'a' && c <= 'z') || c == '_';
}

[[nodiscard]] constexpr bool IsIdentChar(char c) noexcept {
    return IsIdentStart(c) || (c >= '0' && c <= '9');
}

[[nodiscard]] constexpr bool IsDigit(char c) noexcept {
    return c >= '0' && c <= '9';
}

/**
 * @brief Lunghezza del prefisso "<file>.<ext>:<riga>:" (piu' gli spazi che
 * seguono) all'inizio di @p s, oppure 0 se il prefisso non c'e'.
 */
[[nodiscard]] inline std::size_t SourceLocationPrefixLength(std::string_view s) noexcept {
    static constexpr std::string_view kExtensions[] = {"cpp", "cc", "cxx", "c", "hpp", "hh", "hxx", "h"};
    // Il prefisso non contiene spazi: si cercano i '.' solo prima del primo spazio.
    for (std::size_t dot = 0; dot < s.size() && !IsSpace(s[dot]); ++dot) {
        if (s[dot] != '.') {
            continue;
        }
        const std::size_t colon = s.find(':', dot + 1);
        if (colon == std::string_view::npos) {
            return 0;
        }
        const std::string_view ext = s.substr(dot + 1, colon - dot - 1);
        bool known_ext = false;
        for (const std::string_view e : kExtensions) {
            known_ext = known_ext || (ext == e);
        }
        if (!known_ext) {
            continue;
        }
        std::size_t p = colon + 1;
        const std::size_t digits_begin = p;
        while (p < s.size() && IsDigit(s[p])) {
            ++p;
        }
        if (p == digits_begin || p >= s.size() || s[p] != ':') {
            continue;
        }
        ++p;
        while (p < s.size() && IsSpace(s[p])) {
            ++p;
        }
        return p;
    }
    return 0;
}

/**
 * @brief Lunghezza dell'etichetta interna iniziale di @p s (separatore e spazi
 * compresi), oppure 0 se non c'e'.
 */
[[nodiscard]] inline std::size_t InternalLabelLength(std::string_view s) noexcept {
    std::size_t p = 0;
    if (s.empty() || !IsIdentStart(s[0])) {
        return 0;
    }
    while (p < s.size() && IsIdentChar(s[p])) {
        ++p;
    }
    // Qualificazioni "::Nome"
    while (p + 2 < s.size() && s[p] == ':' && s[p + 1] == ':' && IsIdentStart(s[p + 2])) {
        p += 2;
        while (p < s.size() && IsIdentChar(s[p])) {
            ++p;
        }
    }
    // Separatore ':' oppure ' -', seguito da almeno uno spazio; 0 se assente.
    const auto separator_end = [s](std::size_t q) noexcept -> std::size_t {
        std::size_t r = 0;
        if (q < s.size() && s[q] == ':') {
            r = q + 1;
        } else if (q + 1 < s.size() && s[q] == ' ' && s[q + 1] == '-') {
            r = q + 2;
        } else {
            return 0;
        }
        if (r >= s.size() || !IsSpace(s[r])) {
            return 0;
        }
        while (r < s.size() && IsSpace(s[r])) {
            ++r;
        }
        return r;
    };
    // " error" / " Error" opzionale: prima si prova con, poi senza.
    if (p + 6 <= s.size() && s[p] == ' ' && (s[p + 1] == 'e' || s[p + 1] == 'E') &&
        s.substr(p + 2, 4) == "rror") {
        if (const std::size_t r = separator_end(p + 6); r != 0) {
            return r;
        }
    }
    return separator_end(p);
}

[[nodiscard]] inline std::string_view Trim(std::string_view s) noexcept {
    while (!s.empty() && IsSpace(s.front())) {
        s.remove_prefix(1);
    }
    while (!s.empty() && IsSpace(s.back())) {
        s.remove_suffix(1);
    }
    return s;
}

/**
 * @brief Restituisce il messaggio di errore ripulito (v. descrizione del file).
 */
[[nodiscard]] inline std::string Clean(std::string_view msg) {
    std::string_view out = msg;
    out.remove_prefix(SourceLocationPrefixLength(out));
    out.remove_prefix(InternalLabelLength(out));
    out = Trim(out);
    if (out.empty()) {
        out = Trim(msg);
    }
    return std::string(out);
}

}  // namespace py_error_message
