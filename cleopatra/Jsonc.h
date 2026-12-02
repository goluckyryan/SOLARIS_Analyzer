#ifndef SOLARIS_JSONC_H
#define SOLARIS_JSONC_H

/// JSONC reader for every SOLARIS analysis config: JSON plus `//` and `/* */` comments and
/// trailing commas. One header, no ROOT dependency (works compiled, under ACLiC, and in the Qt DAQ).
///
///   jsonc::json cfg = jsonc::ParseFile("detectorGeo.jsonc");   // throws jsonc::Error
///   double B = cfg.at("Bfield_T").get<double>();
///
/// The same rules are implemented in cleopatra/jsonc.py; tests/jsonc/ holds the shared cases that
/// both must accept or reject identically. Keep the two in step.
///
/// Rules on top of strict JSON (RFC 8259):
///   - `// ...` to end of line, and `/* ... */` (not nested) are comments, outside strings only.
///   - A comma directly before `}` or `]` (whitespace/comments in between allowed) is ignored,
///     but only after a value: `[,]`, `{,}`, `[1,,]` stay errors.
///   - A leading UTF-8 byte-order mark is ignored.
///   - Duplicate keys in one object are an error (a typo'd copy must not silently win).
///   - NaN / Infinity are not numbers (errors), as in strict JSON.
///
/// Strip() replaces comments and ignored commas by spaces (newlines are kept), so every byte keeps
/// its position and error line:column numbers refer to the file as written.
///
/// cleopatra/json.hpp — where it comes from (do not edit it; replace it with a newer release instead):
///   nlohmann/json 3.12.0, single-header release, MIT license (SPDX header at the top of the file)
///   https://github.com/nlohmann/json/releases/download/v3.12.0/json.hpp
///   SHA-256 aaf127c04cb31c406e5b04a63f1ae89369fccde6d8fa7cdda1ed4f32dfc5de63   (added 2026-12-01)
/// It is kept in the repo, not taken from the system, so every machine (DAQ box, Mac, laptops) builds
/// the same version with nothing to install; Ubuntu's nlohmann-json3-dev is 3.11.3. No released
/// nlohmann/json skips trailing commas, which is why Strip() does that here. Only this header should
/// include json.hpp, so a replacement or upgrade touches one file.

#include <fstream>
#include <set>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

#include "json.hpp"

namespace jsonc {

using json = nlohmann::json;

/// A parse error; what() is "source:line:col: message" (or "source: message" when the position is
/// unknown, line == 0). line/col are 1-based, col counts bytes.
class Error : public std::runtime_error {
public:
  std::string source;
  size_t line, col;
  Error(const std::string & src, size_t ln, size_t cl, const std::string & msg)
    : std::runtime_error(src + (ln > 0 ? ":" + std::to_string(ln) + ":" + std::to_string(cl) : std::string()) + ": " + msg),
      source(src), line(ln), col(cl) {}
};

/// 1-based line and column of byte `offset` in `text`.
inline void LineCol(const std::string & text, size_t offset, size_t & line, size_t & col){
  line = 1; col = 1;
  if( offset > text.size() ) offset = text.size();
  for( size_t i = 0; i < offset; i++ ){
    if( text[i] == '\n' ){ line++; col = 1; } else { col++; }
  }
}

/// Comments and trailing commas -> spaces; a leading BOM -> spaces. Byte positions are preserved.
/// Throws Error only for an unterminated block comment; every other problem is left for the JSON
/// parser, which then reports it at the right place.
inline std::string Strip(const std::string & text, const std::string & source = "<text>"){
  std::string out = text;
  size_t i = 0;
  const size_t n = out.size();

  if( n >= 3 && (unsigned char)out[0] == 0xEF && (unsigned char)out[1] == 0xBB && (unsigned char)out[2] == 0xBF ){
    out[0] = out[1] = out[2] = ' ';
    i = 3;
  }

  char   lastSig = 0;            /// last significant character seen (a string counts as '"')
  bool   commaPending = false;   /// a ',' that a following '}' or ']' would make trailing
  size_t commaPos = 0;
  char   beforeComma = 0;        /// the significant character before that comma

  while( i < n ){
    const char c = out[i];

    if( c == '"' ){                                   /// string: copy verbatim, honour escapes
      i++;
      while( i < n && out[i] != '"' ){
        if( out[i] == '\\' && i + 1 < n ) i++;
        if( out[i] == '\n' ) break;                   /// unterminated: let the parser report it
        i++;
      }
      if( i < n && out[i] == '"' ) i++;
      lastSig = '"';
      commaPending = false;
      continue;
    }

    if( c == '/' && i + 1 < n && out[i+1] == '/' ){   /// line comment
      while( i < n && out[i] != '\n' ){ if( out[i] != '\r' ) out[i] = ' '; i++; }
      continue;
    }

    if( c == '/' && i + 1 < n && out[i+1] == '*' ){   /// block comment
      const size_t start = i;
      out[i] = out[i+1] = ' ';
      i += 2;
      bool closed = false;
      while( i < n ){
        if( out[i] == '*' && i + 1 < n && out[i+1] == '/' ){ out[i] = out[i+1] = ' '; i += 2; closed = true; break; }
        if( out[i] != '\n' && out[i] != '\r' ) out[i] = ' ';
        i++;
      }
      if( !closed ){
        size_t ln, cl; LineCol(text, start, ln, cl);
        throw Error(source, ln, cl, "unterminated /* comment");
      }
      continue;
    }

    if( c == ' ' || c == '\t' || c == '\n' || c == '\r' ){ i++; continue; }

    /// a significant character
    if( (c == '}' || c == ']') && commaPending && beforeComma != '[' && beforeComma != '{' && beforeComma != ',' ){
      out[commaPos] = ' ';                            /// trailing comma after a value: drop it
    }
    if( c == ',' ){
      commaPending = true;
      commaPos = i;
      beforeComma = lastSig;
    }else{
      commaPending = false;
    }
    lastSig = c;
    i++;
  }
  return out;
}

namespace detail {
  /// nlohmann keeps one value per key silently; this callback rejects a repeated key instead.
  struct DuplicateKeyCheck {
    std::vector<std::set<std::string>> keys;   /// one set per open object
    std::vector<bool> isObject;                /// container stack
    std::string duplicate;                     /// set when a duplicate is found
    bool operator()(int /*depth*/, json::parse_event_t event, json & parsed){
      switch( event ){
        case json::parse_event_t::object_start: isObject.push_back(true);  keys.emplace_back(); break;
        case json::parse_event_t::array_start:  isObject.push_back(false); break;
        case json::parse_event_t::object_end:   isObject.pop_back(); keys.pop_back(); break;
        case json::parse_event_t::array_end:    isObject.pop_back(); break;
        case json::parse_event_t::key: {
          const std::string k = parsed.get<std::string>();
          if( !keys.back().insert(k).second && duplicate.empty() ) duplicate = k;
          break;
        }
        default: break;
      }
      return true;
    }
  };
}

/// Parse JSONC text. `source` names the input in error messages (usually the file path).
inline json Parse(const std::string & text, const std::string & source = "<text>"){
  const std::string stripped = Strip(text, source);
  detail::DuplicateKeyCheck check;
  json result;
  try{
    result = json::parse(stripped, std::ref(check), /*allow_exceptions*/ true, /*ignore_comments*/ false);
  }catch( const json::parse_error & e ){
    /// e.byte is the 1-based position of the character that failed (0 if unknown)
    size_t ln, cl; LineCol(text, e.byte > 0 ? e.byte - 1 : 0, ln, cl);
    std::string msg = e.what();
    const size_t p = msg.find("] ");                 /// drop the "[json.exception.parse_error.101] " prefix
    if( p != std::string::npos ) msg = msg.substr(p + 2);
    if( msg.rfind("parse error at line", 0) == 0 ){  /// and nlohmann's own position: ours is above
      const size_t q = msg.find(": ");
      if( q != std::string::npos ) msg = msg.substr(q + 2);
    }
    throw Error(source, ln, cl, msg);
  }
  if( !check.duplicate.empty() ){
    throw Error(source, 0, 0, "duplicate key \"" + check.duplicate + "\"");
  }
  return result;
}

/// Read and parse a JSONC file. Throws Error if the file cannot be read or does not parse.
inline json ParseFile(const std::string & path){
  std::ifstream in(path, std::ios::binary);
  if( !in ) throw Error(path, 0, 0, "cannot open file");
  std::stringstream buffer;
  buffer << in.rdbuf();
  return Parse(buffer.str(), path);
}

} // namespace jsonc

#endif
