// The errors of the vendored ITensor library as C++ exceptions.
//
// ITensor's own itensor/util/error.h ends every Error("...") with abort(),
// which kills the Python process and the session of the user with it. This
// header takes its place: it sets the include guard of that file and
// declares the same names, with error() throwing ITError, which pybind11
// turns into a RuntimeError. bindings.cc includes it before anything of
// ITensor.
//
// It reaches the compiled library too, with no edit and no rebuild of it.
// There error() is an inline function, so a weak symbol that every object
// file of libitensor.a calls (285 calls), and the ordinary definitions
// below, in the one source file of the extension, replace it when the
// extension is linked. Four functions of the library hold their own copy of
// the abort (findIndex() on two matching indices, TagSet::addTag(),
// small_map and CProps, a full table each), and those still end the process.
//
// This is a backstop. What dmrgpy checks itself throws a message that names
// the input, and a method that a throw can leave half way keeps the session
// usable (Chain::gs_energy drops a state that a failed solve swept).
#ifndef DMRGPY_ITENSOR_ERROR_H
#define DMRGPY_ITENSOR_ERROR_H

#ifdef _error_h
#error "itensor_error.h has to come before every ITensor header"
#endif
#define _error_h // the include guard of itensor/util/error.h

#include <cstdlib>
#include <iostream>
#include <stdexcept>
#include <string>

namespace itensor {

#define Error(exp)  error(exp, __LINE__, __FILE__)

// as in itensor/util/error.h
struct ITError : std::runtime_error
    {
    explicit
    ITError(const std::string& message = "")
      : std::runtime_error(message) { }
    virtual
    ~ITError() { }
    };

struct ResultIsZero : ITError
    {
    ResultIsZero(const std::string& message)
        : ITError(message)
        { }
    };

inline std::ostream&
operator<<(std::ostream& s, const ITError& e)
    {
    s << e.what();
    return s;
    }

// not inline: the one definition of the extension, which the linker
// prefers over the weak ones of libitensor.a
[[noreturn]] void
error(const std::string& s)
    {
    throw ITError("ITensor: "+s);
    }

[[noreturn]] void
error(const std::string& s, int line, const char* file = 0)
    {
    std::string where = file ? file : "";
    auto cut = where.rfind('/');
    if (cut!=std::string::npos) where = where.substr(cut+1);
    throw ITError("ITensor: "+s+" ("+where+", line "+std::to_string(line)+")");
    }

} // namespace itensor

#endif
