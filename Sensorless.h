#ifndef __Sensorless_H
#define __Sensorless_H
#include "mc_type.h"

struct Estimate_struct Sensorless_own(float U1alpha,float U1beta,float I1alpha,float I1beta,char flag);
struct Estimate_struct Sensorless_SOGI(float Uao,float speed_set,char flag);
struct Estimate_struct Sensorless_SMO(float U1alpha,float U1beta,float I1alpha,float I1beta,char flag);
struct Estimate_struct Sensorless_SMOandSOGI(float U1alpha,float U1beta,float I1alpha,float I1beta,float speed_set,char flag);
struct Estimate_struct Sensorless_ASMO(float U1alpha,float U1beta,float I1alpha,float I1beta,char flag);
struct Estimate_struct Sensorless_SMO1(float U1alpha,float U1beta,float I1alpha,float I1beta,char flag);
struct Estimate_struct Sensorless_NO(float U1alpha,float U1beta,float I1alpha,float I1beta,char flag);
struct Estimate_struct Sensorless_STSMO(float U1alpha,float U1beta,float I1alpha,float I1beta,char flag);
struct Estimate_struct Sensorless_SOGI_Psi(float U1alpha,float U1beta,float I1alpha,float I1beta,float speed_set,char flag);
struct Estimate_struct Sensorless_SMOandDSOGI(float U1alpha,float U1beta,float I1alpha,float I1beta,float speed_set,char flag);
struct Estimate_struct Sensorless_STSMOandDSOGI(float U1alpha,float U1beta,float I1alpha,float I1beta,float speed_set,char flag);
struct Estimate_struct Sensorless_HSMO(float U1alpha,float U1beta,float I1alpha,float I1beta,char flag);
struct Estimate_struct Sensorless_HSMO_CSOGI(float U1alpha,float U1beta,float I1alpha,float I1beta,float speed_set,char flag);
struct Estimate_struct Sensorless_ActiveFlux(float U1alpha,float U1beta,float I1alpha,float I1beta,float speed_set,char flag);

#endif