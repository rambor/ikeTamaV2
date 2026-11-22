//
// Copyright 2026 Robert P. Rambo
//
// Licensed under the Apache License, Version 2.0 (the "License");
// you may not use this file except in compliance with the License.
// You may obtain a copy of the License at
//
//     http://www.apache.org/licenses/LICENSE-2.0
//
// Unless required by applicable law or agreed to in writing, software
// distributed under the License is distributed on an "AS IS" BASIS,
// WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
// See the License for the specific language governing permissions and
// limitations under the License.
//
// CommandLine: the part of boost::program_options that ikeTama uses, in standard C++17 (header only), with the same
// spelling so that main.cpp only changes "namespace po = boost::program_options" to "namespace po = cli".
//
//   po::options_description desc(text);
//   desc.add_options()("help,h", "text")("sym,o", po::value<std::string>(&sym)->default_value("C1"), "text")
//                     ("refine,f", po::bool_switch(&refine), "text")("dat", po::value<std::vector<std::string>>(&v), "");
//   po::positional_options_description pos; pos.add("dat", 1);
//   po::variables_map vm;
//   po::store(po::command_line_parser(argc, argv).options(desc).positional(pos).run(), vm); po::notify(vm);
//   vm.count("sym"), vm["dat"].empty(), vm["dat"].as<std::vector<std::string>>(), std::cout << desc;
//
// Behaviour as Boost's default command-line style:
//   --name value, --name=value, -n value, -nvalue, grouped switches -df; unique prefixes of long names (--refi = --refine);
//   bool_switch: flag, no value; a value option needs a value (a negative number is taken as a value);
//   unlike Boost, a negative number for an unsigned option is an error (Boost wraps -3 to 4294967293).
//   vector<T> values accumulate (repeated option and positional); other options may be given only once;
//   vm.count(name) is 1 for an option given on the command line or with a default (bool_switch defaults to false);
//   errors (cli::error): unrecognised option, ambiguous option, missing value, invalid value, repeated option,
//   too many positional arguments.
#ifndef IKETAMA_COMMANDLINE_H
#define IKETAMA_COMMANDLINE_H

#include <any>
#include <cctype>
#include <cstdlib>
#include <iomanip>
#include <map>
#include <memory>
#include <ostream>
#include <sstream>
#include <stdexcept>
#include <string>
#include <type_traits>
#include <utility>
#include <vector>

namespace cli {

struct error : public std::runtime_error { using std::runtime_error::runtime_error; };
struct required_option : public error { using error::error; };   // kept for catch blocks written for Boost

namespace detail {
    template <class T> struct is_vector : std::false_type {};
    template <class T, class A> struct is_vector<std::vector<T, A>> : std::true_type {};

    inline bool parseBool(const std::string &s, bool &out){
        std::string t; for (char c : s) t += (char)std::tolower((unsigned char)c);
        if (t == "1" || t == "true" || t == "yes" || t == "on")  { out = true;  return true; }
        if (t == "0" || t == "false" || t == "no" || t == "off") { out = false; return true; }
        return false;
    }
    template <class T> bool parseOne(const std::string &s, T &out){
        if constexpr (std::is_same_v<T, std::string>) { out = s; return true; }
        else if constexpr (std::is_same_v<T, bool>) { return parseBool(s, out); }
        else {
            if constexpr (std::is_unsigned_v<T>) { size_t p = s.find_first_not_of(" \t"); if (p != std::string::npos && s[p] == '-') return false; }
            std::istringstream in(s); T v; in >> v;
            if (in.fail()) return false;
            in >> std::ws; if (!in.eof()) return false;          // trailing characters: invalid
            out = v; return true;
        }
    }
    template <class T> std::string toText(const T &v){
        if constexpr (std::is_same_v<T, std::string>) return v;
        else if constexpr (std::is_same_v<T, bool>) return v ? "1" : "0";
        else { std::ostringstream o; o << v; return o.str(); }
    }
}

// value semantic (owned by the options_description)
class value_semantic {
public:
    virtual ~value_semantic() = default;
    virtual bool takesValue() const = 0;
    virtual bool multiple() const = 0;                 // vector: accumulates
    virtual bool hasDefault() const = 0;
    virtual std::string defaultText() const = 0;
    virtual std::any defaultAny() const = 0;
    virtual std::any parse(const std::string &text, const std::any &previous, const std::string &option) const = 0;
    virtual std::any flagValue() const { return std::any(); }  // bool_switch: value when given
    virtual void notify(const std::any &value) const = 0;      // write to the bound variable
};

template <class T>
class typed_value : public value_semantic {
    T *target; bool hasDef = false; T def{}; std::string defText; bool isSwitch = false;
public:
    explicit typed_value(T *p, bool asSwitch = false) : target(p), isSwitch(asSwitch) { if (asSwitch){ hasDef = true; def = T(); defText = "0"; } }
    typed_value * default_value(const T &v){ hasDef = true; def = v; defText = detail::toText(v); return this; }
    typed_value * default_value(const T &v, const std::string &text){ hasDef = true; def = v; defText = text; return this; }
    bool takesValue() const override { return !isSwitch; }
    bool multiple() const override { return detail::is_vector<T>::value; }
    bool hasDefault() const override { return hasDef; }
    std::string defaultText() const override { return defText; }
    std::any defaultAny() const override { return std::any(def); }
    std::any flagValue() const override { if constexpr (std::is_same_v<T, bool>) return std::any(true); else return std::any(); }
    std::any parse(const std::string &text, const std::any &previous, const std::string &option) const override {
        if constexpr (detail::is_vector<T>::value) {
            T v = previous.has_value() ? std::any_cast<T>(previous) : T();
            typename T::value_type one{};
            if (!detail::parseOne(text, one)) throw error("the argument ('" + text + "') for option '--" + option + "' is invalid");
            v.push_back(one); return std::any(v);
        } else {
            T v{};
            if (!detail::parseOne(text, v)) throw error("the argument ('" + text + "') for option '--" + option + "' is invalid");
            return std::any(v);
        }
    }
    void notify(const std::any &value) const override { if (target && value.has_value()) *target = std::any_cast<T>(value); }
};

template <class T> typed_value<T> * value(){ return new typed_value<T>(nullptr); }
template <class T> typed_value<T> * value(T *p){ return new typed_value<T>(p); }
inline typed_value<bool> * bool_switch(){ return new typed_value<bool>(nullptr, true); }
inline typed_value<bool> * bool_switch(bool *p){ return new typed_value<bool>(p, true); }

struct option {
    std::string longName, shortName, description;
    std::shared_ptr<value_semantic> semantic;          // null: flag without value (e.g. help)
};

class options_description {
    std::string caption; std::vector<option> opts;
public:
    explicit options_description(std::string text = "") : caption(std::move(text)) {}
    class builder {
        options_description &d;
    public:
        explicit builder(options_description &o) : d(o) {}
        builder & operator()(const std::string &names, const char *description){ d.add(names, nullptr, description); return *this; }
        builder & operator()(const std::string &names, value_semantic *s, const char *description = ""){ d.add(names, s, description); return *this; }
    };
    builder add_options(){ return builder(*this); }
    void add(const std::string &names, value_semantic *s, const std::string &description){
        option o; const size_t c = names.find(',');
        o.longName = names.substr(0, c); if (c != std::string::npos) o.shortName = names.substr(c+1);
        o.description = description; o.semantic.reset(s);
        for (auto &x : opts) if (x.longName == o.longName) throw error("option '--" + o.longName + "' defined twice");
        opts.push_back(std::move(o));
    }
    const std::vector<option> & options() const { return opts; }
    const option * findLong(const std::string &name) const {   // exact, else unique prefix
        for (auto &o : opts) if (o.longName == name) return &o;
        std::vector<const option *> hits;
        for (auto &o : opts) if (!name.empty() && o.longName.compare(0, name.size(), name) == 0) hits.push_back(&o);
        if (hits.size() > 1){ std::string list; for (auto *h : hits) list += " --" + h->longName;
            throw error("option '--" + name + "' is ambiguous and matches" + list); }
        return hits.empty() ? nullptr : hits[0];
    }
    const option * findShort(const std::string &s) const {
        const option *hit = nullptr; std::string list;
        for (auto &o : opts) if (o.shortName == s){ if (hit) list += " --" + o.longName; else { hit = &o; list = " --" + o.longName; } }
        if (hit && list.find(' ', 1) != std::string::npos) throw error("option '-" + s + "' is ambiguous and matches" + list);
        return hit;
    }
    friend std::ostream & operator<<(std::ostream &out, const options_description &d){
        if (!d.caption.empty()) out << d.caption << ":\n";
        std::vector<std::string> left; size_t w = 0;
        for (auto &o : d.opts){
            std::string l = "  " + (o.shortName.empty() ? std::string("--") + o.longName : "-" + o.shortName + " [ --" + o.longName + " ]");
            if (o.semantic && o.semantic->takesValue()){ l += " arg"; if (o.semantic->hasDefault()) l += " (=" + o.semantic->defaultText() + ")"; }
            left.push_back(l); w = std::max(w, l.size());
        }
        for (size_t i=0; i<d.opts.size(); i++) out << std::left << std::setw((int)w + 2) << left[i] << d.opts[i].description << "\n";
        return out;
    }
};

class positional_options_description {
    std::vector<std::pair<std::string, int>> slots;    // name, max count (-1 = unlimited)
public:
    positional_options_description & add(const char *name, int maxCount){ slots.emplace_back(name, maxCount); return *this; }
    const std::vector<std::pair<std::string, int>> & entries() const { return slots; }
};

class variable_value {
    std::any v; bool def = false;
public:
    variable_value() = default;
    variable_value(std::any value, bool defaulted) : v(std::move(value)), def(defaulted) {}
    bool empty() const { return !v.has_value(); }
    bool defaulted() const { return def; }
    const std::any & value() const { return v; }
    template <class T> const T & as() const {
        const T *p = std::any_cast<T>(&v);
        if (!p) throw error(v.has_value() ? "option value requested with the wrong type" : "option value requested but not set");
        return *p;
    }
};

class variables_map {
    std::map<std::string, variable_value> m; const options_description *desc = nullptr;
    friend void store(const class parsed_options &, variables_map &);
    friend void notify(variables_map &);
public:
    size_t count(const std::string &name) const { auto it = m.find(name); return (it != m.end() && !it->second.empty()) ? 1 : 0; }
    const variable_value & operator[](const std::string &name) const {
        static const variable_value none; auto it = m.find(name); return it == m.end() ? none : it->second; }
};

class parsed_options {
public:
    const options_description *desc = nullptr;
    std::vector<std::pair<const option *, std::string>> given;   // option, value text ("" for flags)
};

class command_line_parser {
    std::vector<std::string> args; const options_description *d = nullptr; const positional_options_description *p = nullptr;
public:
    command_line_parser(int argc, const char * const argv[]){ for (int i=1; i<argc; i++) args.emplace_back(argv[i]); }
    explicit command_line_parser(std::vector<std::string> a) : args(std::move(a)) {}
    command_line_parser & options(const options_description &desc){ d = &desc; return *this; }
    command_line_parser & positional(const positional_options_description &pos){ p = &pos; return *this; }
    parsed_options run() const {
        if (!d) throw error("command_line_parser: no options");
        parsed_options out; out.desc = d;
        std::vector<int> used(p ? p->entries().size() : 0, 0);
        auto isNumber = [](const std::string &s){ char *e = nullptr; std::strtod(s.c_str(), &e); return !s.empty() && e && *e == '\0'; };
        auto addPositional = [&](const std::string &a){
            if (p) for (size_t k=0; k<p->entries().size(); k++){
                const auto &slot = p->entries()[k];
                if (slot.second >= 0 && used[k] >= slot.second) continue;
                const option *o = d->findLong(slot.first);
                if (!o) throw error("positional option '" + slot.first + "' is not defined");
                used[k]++; out.given.emplace_back(o, a); return;
            }
            throw error("too many positional options have been specified on the command line");
        };
        bool onlyPositional = false;
        for (size_t i=0; i<args.size(); i++){
            const std::string &a = args[i];
            if (onlyPositional || a.size() < 2 || a[0] != '-' || isNumber(a)){ addPositional(a); continue; }
            if (a == "--"){ onlyPositional = true; continue; }
            const option *o = nullptr; std::string val; bool hasVal = false, isLong = a[1] == '-';
            std::string shown;
            if (isLong){
                std::string name = a.substr(2); const size_t eq = name.find('=');
                if (eq != std::string::npos){ val = name.substr(eq+1); hasVal = true; name = name.substr(0, eq); }
                o = d->findLong(name); shown = "--" + name;
            } else {
                const std::string s = a.substr(1, 1); o = d->findShort(s); shown = "-" + s;
                if (a.size() > 2){ val = a.substr(2); hasVal = true; }
            }
            if (!o) throw error("unrecognised option '" + shown + "'");
            const bool takes = o->semantic && o->semantic->takesValue();
            if (!takes && !isLong && hasVal){             // grouped switches: -df = -d -f
                out.given.emplace_back(o, std::string());
                for (size_t k=2; k<a.size(); k++){
                    const std::string s(1, a[k]); const option *g = d->findShort(s);
                    if (!g) throw error("unrecognised option '-" + s + "'");
                    if (g->semantic && g->semantic->takesValue()){   // the rest of the token is its value: -dc3
                        if (k+1 < a.size()) out.given.emplace_back(g, a.substr(k+1));
                        else if (i+1 < args.size()) out.given.emplace_back(g, args[++i]);
                        else throw error("the required argument for option '--" + g->longName + "' is missing");
                        break;
                    }
                    out.given.emplace_back(g, std::string());
                }
                continue;
            }
            if (!takes){
                if (hasVal) throw error("option '--" + o->longName + "' does not take any arguments");
                out.given.emplace_back(o, std::string()); continue;
            }
            if (!hasVal){
                if (i+1 >= args.size() || (args[i+1].size() > 1 && args[i+1][0] == '-' && !isNumber(args[i+1])))
                    throw error("the required argument for option '--" + o->longName + "' is missing");
                val = args[++i];
            }
            out.given.emplace_back(o, val);
        }
        return out;
    }
};

inline void store(const parsed_options &parsed, variables_map &vm){
    vm.desc = parsed.desc;
    std::map<std::string, int> seen;
    for (auto &g : parsed.given){
        const option &o = *g.first;
        auto &slot = vm.m[o.longName];
        if (!o.semantic){ slot = variable_value(std::any(true), false); continue; }      // flag without value (help)
        if (!o.semantic->takesValue()){ slot = variable_value(o.semantic->flagValue(), false); continue; }   // bool_switch
        if (seen[o.longName]++ && !o.semantic->multiple()) throw error("option '--" + o.longName + "' cannot be specified more than once");
        const std::any prev = (!slot.empty() && !slot.defaulted()) ? slot.value() : std::any();
        slot = variable_value(o.semantic->parse(g.second, prev, o.longName), false);
    }
    for (auto &o : parsed.desc->options())                    // defaults for what was not given
        if (o.semantic && o.semantic->hasDefault() && vm.m[o.longName].empty()) vm.m[o.longName] = variable_value(o.semantic->defaultAny(), true);
}

inline void notify(variables_map &vm){
    if (!vm.desc) return;
    for (auto &o : vm.desc->options()){
        if (!o.semantic) continue;
        auto it = vm.m.find(o.longName);
        if (it != vm.m.end() && !it->second.empty()) o.semantic->notify(it->second.value());
    }
}

} // namespace cli
#endif //IKETAMA_COMMANDLINE_H
