#include "perf_scope.hpp"
namespace { perf_scope::Count c; }
extern "C" void begin_check(){perf_scope::prefer(); c=perf_scope::sample();}
extern "C" int end_check(){return int(perf_scope::accept(c));}
