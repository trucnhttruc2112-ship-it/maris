// Minimal, dependency-free JSON DOM parser (sufficient for the competition input format).
// Output layouts (which can contain >1e6 placements) are parsed by the streaming parser in layout_io.hpp.
#pragma once
#include <cstdlib>
#include <map>
#include <memory>
#include <stdexcept>
#include <string>
#include <vector>

namespace minijson {

struct Value {
    enum Kind { Null, Bool, Num, Str, Arr, Obj } kind = Null;
    double n = 0;
    bool b = false;
    std::string s;
    std::vector<Value> a;
    std::vector<std::pair<std::string, Value>> o;

    double num() const { if (kind != Num) throw std::runtime_error("json: number expected"); return n; }
    const std::string& str() const { if (kind != Str) throw std::runtime_error("json: string expected"); return s; }
    const std::vector<Value>& arr() const { if (kind != Arr) throw std::runtime_error("json: array expected"); return a; }
    bool has(const std::string& k) const { if (kind != Obj) return false; for (auto& kv : o) if (kv.first == k) return true; return false; }
    const Value& at(const std::string& k) const {
        if (kind != Obj) throw std::runtime_error("json: object expected");
        for (auto& kv : o) if (kv.first == k) return kv.second;
        throw std::runtime_error("json: missing key " + k);
    }
};

struct Parser {
    const char* p; const char* e;
    explicit Parser(const std::string& t) : p(t.data()), e(t.data() + t.size()) {}
    Parser(const char* b, const char* en) : p(b), e(en) {}
    void ws() { while (p < e && (*p == ' ' || *p == '\n' || *p == '\r' || *p == '\t')) p++; }
    [[noreturn]] void fail(const char* m) { throw std::runtime_error(std::string("json parse error: ") + m); }
    void expect(char c) { ws(); if (p >= e || *p != c) fail("unexpected character"); p++; }
    static void utf8(std::string& out, unsigned cp) {
        if (cp < 0x80) out += (char)cp;
        else if (cp < 0x800) { out += (char)(0xC0 | (cp >> 6)); out += (char)(0x80 | (cp & 63)); }
        else if (cp < 0x10000) { out += (char)(0xE0 | (cp >> 12)); out += (char)(0x80 | ((cp >> 6) & 63)); out += (char)(0x80 | (cp & 63)); }
        else { out += (char)(0xF0 | (cp >> 18)); out += (char)(0x80 | ((cp >> 12) & 63)); out += (char)(0x80 | ((cp >> 6) & 63)); out += (char)(0x80 | (cp & 63)); }
    }
    std::string string() {
        expect('"');
        std::string r;
        while (p < e && *p != '"') {
            if (*p == '\\') {
                p++; if (p >= e) fail("bad escape");
                char c = *p++;
                switch (c) {
                    case 'n': r += '\n'; break; case 't': r += '\t'; break; case 'r': r += '\r'; break;
                    case 'b': r += '\b'; break; case 'f': r += '\f'; break;
                    case 'u': {
                        if (e - p < 4) fail("bad \\u");
                        unsigned cp = (unsigned)std::strtoul(std::string(p, 4).c_str(), nullptr, 16); p += 4;
                        if (cp >= 0xD800 && cp < 0xDC00 && e - p >= 6 && p[0] == '\\' && p[1] == 'u') {
                            unsigned lo = (unsigned)std::strtoul(std::string(p + 2, 4).c_str(), nullptr, 16);
                            p += 6; cp = 0x10000 + ((cp - 0xD800) << 10) + (lo - 0xDC00);
                        }
                        utf8(r, cp); break;
                    }
                    default: r += c;
                }
            } else r += *p++;
        }
        if (p >= e) fail("unterminated string");
        p++;
        return r;
    }
    double number() {
        ws();
        char* end = nullptr;
        double v = std::strtod(p, &end);
        if (end == p) fail("number expected");
        p = end;
        return v;
    }
    Value value() {
        ws();
        if (p >= e) fail("unexpected end");
        Value v;
        char c = *p;
        if (c == '{') {
            p++; v.kind = Value::Obj; ws();
            if (p < e && *p == '}') { p++; return v; }
            for (;;) {
                std::string k = string(); expect(':');
                v.o.emplace_back(std::move(k), value());
                ws(); if (p < e && *p == ',') { p++; continue; }
                expect('}'); break;
            }
        } else if (c == '[') {
            p++; v.kind = Value::Arr; ws();
            if (p < e && *p == ']') { p++; return v; }
            for (;;) {
                v.a.push_back(value());
                ws(); if (p < e && *p == ',') { p++; continue; }
                expect(']'); break;
            }
        } else if (c == '"') { v.kind = Value::Str; v.s = string(); }
        else if (c == 't' && e - p >= 4) { p += 4; v.kind = Value::Bool; v.b = true; }
        else if (c == 'f' && e - p >= 5) { p += 5; v.kind = Value::Bool; v.b = false; }
        else if (c == 'n' && e - p >= 4) { p += 4; v.kind = Value::Null; }
        else { v.kind = Value::Num; v.n = number(); }
        return v;
    }
};

inline Value parse(const std::string& text) { Parser ps(text); Value v = ps.value(); return v; }

} // namespace minijson
