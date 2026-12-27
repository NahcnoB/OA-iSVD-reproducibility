#pragma once
#include <libproc.h>
#include <sys/resource.h>
#include <unistd.h>
#include <pthread/qos.h>
#include <cstdio>
#include <cstdlib>
#include <cstdint>
#include <stdexcept>
namespace perf_scope {
using Count=struct rusage_info_v6;
inline void prefer(){
  const int err=pthread_set_qos_class_self_np(QOS_CLASS_USER_INTERACTIVE,0);
  if(err || qos_class_self()<QOS_CLASS_USER_INTERACTIVE) throw std::runtime_error("P QoS request failed");
}
inline Count sample(){
  Count ru{};
  if(proc_pid_rusage(getpid(),RUSAGE_INFO_V6,reinterpret_cast<rusage_info_t*>(&ru))!=0)
    throw std::runtime_error("No v6 process counters");
  return ru;
}
inline bool accept(const Count &a){
  auto b=sample();
  const auto u=b.ri_user_time-a.ri_user_time, k=b.ri_system_time-a.ri_system_time,
    up=b.ri_user_ptime-a.ri_user_ptime, kp=b.ri_system_ptime-a.ri_system_ptime,
    i=b.ri_instructions-a.ri_instructions, ip=b.ri_pinstructions-a.ri_pinstructions,
    c=b.ri_cycles-a.ri_cycles, cp=b.ri_pcycles-a.ri_pcycles;
  const char* path=std::getenv("POD_CORE_RECORD");
  FILE* f=path?std::fopen(path,"wx"):stderr;
  if(!f) throw std::runtime_error("P-core counter log");
  std::fprintf(f,"%d,%d,%llu,%llu,%llu,%llu,%llu,%llu,%llu,%llu\n",
         getpid(),int(qos_class_self()),u,up,k,kp,i,ip,c,cp);
  if(path && std::fclose(f)) throw std::runtime_error("P-core counter flush");
  if(!i || !c || !u || up>u || kp>k || ip>i || cp>c) throw std::runtime_error("invalid P-core counters");
  return u==up && k==kp && c==cp && i==ip;
}
}
