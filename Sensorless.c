#include "Sensorless.h"
#include "math.h"
#include "arm_math.h"
#include "global_variable.h"

extern float Psi_f;
extern float Ealpha,Ebeta;
extern float Ealpha0,Ebeta0;
extern float Ealpha_q,Ebeta_q;
extern float Ealpha_p,Ebeta_p;
extern float Iestalpha,Iestbeta;
extern float k1_sogi;
extern float k2_sogi;
extern float kp_sogi;
extern float E0;
extern float Kslide;
extern float Kslf;
extern stru_PIparams  struPI_PLL;

extern uint16_t L_act;
extern uint16_t delta_st;
extern uint16_t l2_st;
extern uint16_t gamma_half;
extern float watch1,watch2,watch3,watch4;
extern float Ealpha_last,Ebeta_last;
extern uint16_t Nor_flag;
extern float k_test;
extern float Psi_alpha,Psi_beta;
extern uint16_t gamma1;
extern float fll_int1,fll_int2;
extern float omega_e,omega_e1,omega_e2;
extern float k_fll;
extern float l1;
extern float m1;
extern float R1;
extern float Ld1;
extern float Lq1;
extern float k_flux;
extern float fluxa_alpha,fluxa_beta;

extern uint16_t positive_flag;
extern float k_filter;
extern float E_error;
extern uint16_t ebeta_test_flag;
extern uint16_t we_sogi_flag;




struct Estimate_struct Sensorless_own(float U1alpha,float U1beta,float I1alpha,float I1beta,char flag)
{
	static struct Estimate_struct est={0,0,0};
	float E_amp,mid_Eamp;
 	float tk=0.0001;
	float Ealpha_nor,Ebeta_nor=0;
	
	Ealpha=U1alpha-R1*I1alpha+est.we*Lq1*I1beta;
	Ebeta=U1beta-R1*I1beta-est.we*Lq1*I1alpha;
	//归一化
	E_amp=_sqrtf(Ealpha*Ealpha+Ebeta*Ebeta);
	mid_Eamp=1/E_amp;
	Ealpha_nor=-Ealpha*mid_Eamp;     
	Ebeta_nor=Ebeta*mid_Eamp;
	
	struPI_PLL.Output=PI_Regulator(Ealpha_nor*est.costhe,Ebeta_nor*est.sinthe,&struPI_PLL);

	
	est.the=est.the+tk*struPI_PLL.Output;  //积分器
	if(est.the>6.2831853)
	{
		est.the=est.the-6.2831853;
	}
	else if(est.the<0)
	{
		est.the=est.the+6.2831853;
	}
	if(flag==0)
	{
	 est.the=0;
	}
	est.sinthe=arm_sin_f32(est.the);
	est.costhe=arm_cos_f32(est.the);
	est.we=struPI_PLL.Output;
		
	return est;
	
}
struct Estimate_struct Sensorless_SOGI(float Uao,float speed_set,char flag)
{
	float we_set=speed_set*0.20943951;//2*pi/30
	float x_a;
	static float SOGI_ualfa_integral_2,SOGI_ualfa_integral_3 ;
	
	static struct Estimate_struct est={0,0,0};
	float E_amp,mid_Eamp;
 	float tk=0.0001;
	float Ealpha_nor,Ebeta_nor=0;

	
//	x_a=(Uao - SOGI_ualfa_integral_2)*k1_sogi;
//	SOGI_ualfa_integral_2=SOGI_ualfa_integral_2+we_set*(x_a-SOGI_ualfa_integral_3)*0.0001;
//	Ealpha = SOGI_ualfa_integral_2;
//	SOGI_ualfa_integral_3 = SOGI_ualfa_integral_3 +we_set*SOGI_ualfa_integral_2*0.0001;
//	Ebeta= SOGI_ualfa_integral_3;
	
	//simulink生成代码
	x_a=(Uao - SOGI_ualfa_integral_2)*k1_sogi;
	SOGI_ualfa_integral_2=SOGI_ualfa_integral_2+we_set*(x_a-SOGI_ualfa_integral_3*we_set)*0.0001f;
	Ealpha = SOGI_ualfa_integral_2;
	SOGI_ualfa_integral_3 = SOGI_ualfa_integral_3 +SOGI_ualfa_integral_2*0.0001f;
	Ebeta= SOGI_ualfa_integral_3*we_set;
		//归一化
	E_amp=_sqrtf(Ealpha*Ealpha+Ebeta*Ebeta);
	mid_Eamp=1/E_amp;
	Ealpha_nor=-Ealpha*mid_Eamp;     
	Ebeta_nor=Ebeta*mid_Eamp;
	
	struPI_PLL.Output=PI_Regulator(Ealpha_nor*est.costhe,Ebeta_nor*est.sinthe,&struPI_PLL);
	
	est.the=est.the+tk*struPI_PLL.Output;  //积分器
	if(est.the>6.2831853)
	{
		est.the=est.the-6.2831853;
	}
	else if(est.the<0)
	{
		est.the=est.the+6.2831853;
	}
	if(flag==0)
	{
	 est.the=0;
	}
	est.sinthe=arm_sin_f32(est.the);
	est.costhe=arm_cos_f32(est.the);
	est.we=struPI_PLL.Output;
		
	return est;
	
}


struct Estimate_struct Sensorless_SMO(float U1alpha,float U1beta,float I1alpha,float I1beta,char flag)
{

	static struct Estimate_struct est={0,0,0};
	float E_amp,mid_Eamp;
	float tk=0.0001;

	float Ealpha_last,Ebeta_last;
	static float Ealpha_last1,Ebeta_last1 = 0; //上一次滤波值
	float IalphaError,IbetaError;
	float Zalpha,Zbeta;
	static char fisrt_flag = 1;
	static float Ealpha_nor,Ebeta_nor;
	float we_set=300*0.20943951;//2*pi/30
	float x_b;
	static float x_b_filter=0;
	static float SOGI_ubeta_integral_2,SOGI_ubeta_integral_3 ;

	Iestalpha=0.9721356f*Iestalpha+0.042869f*(U1alpha-Ealpha);  //增益 e^(-R*Ts/Ld),1/R*(1-e^(-R*Ts/Ld))
	Iestbeta=0.9721356f*Iestbeta+0.042869f*(U1beta-Ebeta);
	
	IalphaError = Iestalpha -I1alpha;  //得出观察与实际的误差
    IbetaError = Iestbeta -I1beta;    //同上

//饱和函数	
	if (fabs(IalphaError) < E0)        //如果小于开关设定值就将滑模增益乘以误差与设定值的比
		Zalpha = Kslide*IalphaError/E0;  
    else if (IalphaError >= E0)   //如果大于开关设定值则将滑模增益赋给z
		Zalpha = Kslide;
    else if (IalphaError <= -E0) 
		Zalpha = -Kslide;
	
	if (fabs(IbetaError) < E0)        //如果小于开关设定值就将滑模增益乘以误差与设定值的比
		Zbeta = Kslide*IbetaError/E0;  
    else if (IbetaError >= E0)   //如果大于开关设定值则将滑模增益赋给z
		Zbeta = Kslide;
    else if (IbetaError <= -E0) 
		Zbeta = -Kslide;

//开关函数   需要更大的滤波器（Kslf=0.01）
//    if (IalphaError >0)     
//		Zalpha = Kslide;
//    else if (IalphaError <0) 
//		Zalpha = -Kslide;
//	else if (IalphaError==0)
//		Zalpha =0;
//	
//	if (IbetaError >0)  
//		Zbeta = Kslide;
//    else if (IbetaError <0) 
//		Zbeta = -Kslide;
//	else if (IbetaError==0)
//		Zbeta =0;

	Ealpha = Ealpha + Kslf*(Zalpha-Ealpha); //v->Kslf滤波器增益
	Ebeta = Ebeta + Kslf*(Zbeta-Ebeta);
	
//	x_a=(Uao - SOGI_ualfa_integral_2)*k1_sogi;
//	SOGI_ualfa_integral_2=SOGI_ualfa_integral_2+we_set*(x_a-SOGI_ualfa_integral_3*we_set)*0.0001f;
//	Ealpha = SOGI_ualfa_integral_2;
//	SOGI_ualfa_integral_3 = SOGI_ualfa_integral_3 +SOGI_ualfa_integral_2*0.0001f;
//	Ebeta= SOGI_ualfa_integral_3*we_set;

//	x_b=(Ebeta - SOGI_ubeta_integral_2)*0.1f;
//	SOGI_ubeta_integral_2=SOGI_ubeta_integral_2+we_set*(x_b-SOGI_ubeta_integral_3*we_set)*0.0001f;
////	Ebeta = SOGI_ubeta_integral_2;
//	SOGI_ubeta_integral_3 = SOGI_ubeta_integral_3 +SOGI_ubeta_integral_2*0.0001f;
//	
//	x_b_filter = x_b_filter + 0.03f*(x_b-x_b_filter);
//	Ebeta_q=SOGI_ubeta_integral_3*we_set-x_b_filter;
	
	if(E_amp<1)
	{
	E_amp=1;
	}
	
//	if(Nor_flag==1)
//	{
		E_amp=_sqrtf(Ealpha*Ealpha+Ebeta*Ebeta);
		mid_Eamp=1/E_amp;
		Ealpha_nor=-Ealpha*mid_Eamp;     //归一化
		Ebeta_nor=Ebeta*mid_Eamp;
		struPI_PLL.Output=PI_Regulator(Ealpha_nor*est.costhe,Ebeta_nor*est.sinthe,&struPI_PLL);
//	}
//	else
//	{
//		struPI_PLL.Output=PI_Regulator(-Ealpha*est.costhe,Ebeta*est.sinthe,&struPI_PLL);
//	}

	est.the=est.the+tk*struPI_PLL.Output;  //积分器
	if(est.the>6.2831853)
	{
		est.the=est.the-6.2831853;
	}
	else if(est.the<0)
	{
		est.the=est.the+6.2831853;
	}
	if(flag==0)
	{
	 est.the=0;
	}
	est.sinthe=arm_sin_f32(est.the);
	est.costhe=arm_cos_f32(est.the);
	est.we=struPI_PLL.Output;
		
	return est;
}

struct Estimate_struct Sensorless_SMO1(float U1alpha,float U1beta,float I1alpha,float I1beta,char flag)
{

	static struct Estimate_struct est={0,0,0};
	float E_amp,mid_Eamp;
	float tk=0.0001;

	float Ealpha_last,Ebeta_last;
	static float Ealpha_last1,Ebeta_last1 = 0; //上一次滤波值
	float IalphaError,IbetaError;
	float Zalpha,Zbeta;
	static char fisrt_flag = 1;
	static float Ealpha_nor,Ebeta_nor;

//	Iestalpha=0.9721356f*Iestalpha+0.042869f*(U1alpha-Ealpha);  //增益 e^(-R*Ts/Ld),1/R*(1-e^(-R*Ts/Ld))
//	Iestbeta=0.9721356f*Iestbeta+0.042869f*(U1beta-Ebeta);
	
	Iestalpha+=(735.2941f*U1alpha-294.1176f*Iestalpha-735.2941f*Ealpha)*0.0001f;
	Iestbeta+=(735.2941f*U1beta-294.1176f*Iestbeta-735.2941f*Ebeta)*0.0001f;
	
	IalphaError = Iestalpha -I1alpha;  //得出观察与实际的误差
    IbetaError = Iestbeta -I1beta;    //同上
	
	if (fabs(IalphaError) < E0)        //如果小于开关设定值就将滑模增益乘以误差与设定值的比
		Zalpha = Kslide*IalphaError/E0;  
    else if (IalphaError >= E0)   //如果大于开关设定值则将滑模增益赋给z
		Zalpha = Kslide;
    else if (IalphaError <= -E0) 
		Zalpha = -Kslide;
	
	if (fabs(IbetaError) < E0)        //如果小于开关设定值就将滑模增益乘以误差与设定值的比
		Zbeta = Kslide*IbetaError/E0;  
    else if (IbetaError >= E0)   //如果大于开关设定值则将滑模增益赋给z
		Zbeta = Kslide;
    else if (IbetaError <= -E0) 
		Zbeta = -Kslide;
	
	Ealpha = Ealpha + Kslf*(Zalpha-Ealpha); //v->Kslf滤波器增益
	Ebeta = Ebeta + Kslf*(Zbeta-Ebeta);

	if(E_amp<1)
	{
	E_amp=1;
	}
	
	E_amp=_sqrtf(Ealpha*Ealpha+Ebeta*Ebeta);
	mid_Eamp=1/E_amp;
	Ealpha_nor=-Ealpha*mid_Eamp;     //归一化
	Ebeta_nor=Ebeta*mid_Eamp;
	
	struPI_PLL.Output=PI_Regulator(Ealpha_nor*est.costhe,Ebeta_nor*est.sinthe,&struPI_PLL);
	
	est.the=est.the+tk*struPI_PLL.Output;  //积分器
	if(est.the>6.2831853)
	{
		est.the=est.the-6.2831853;
	}
	else if(est.the<0)
	{
		est.the=est.the+6.2831853;
	}
	if(flag==0)
	{
	 est.the=0;
	}
	est.sinthe=arm_sin_f32(est.the);
	est.costhe=arm_cos_f32(est.the);
	est.we=struPI_PLL.Output;
		
	return est;
}

struct Estimate_struct Sensorless_ASMO(float U1alpha,float U1beta,float I1alpha,float I1beta,char flag)
{

	static struct Estimate_struct est={0,0,0};
	float E_amp,mid_Eamp;
	float tk=0.0001;

	static float Ealpha_last1,Ebeta_last1 = 0; //上一次滤波值
	float IalphaError,IbetaError;
	float Zalpha,Zbeta;
	static char fisrt_flag = 1;
	static float Ealpha_nor,Ebeta_nor;
	
	//自适应变量
	static float Ealpha_out=0,Ebeta_out=0;
	static float Integr_a=0,Integr_b=0;
	float product1=0,product2=0;

	Iestalpha=0.9721356f*Iestalpha+0.042869f*(U1alpha-Ealpha_out);  //增益 e^(-R*Ts/Ld),1/R*(1-e^(-R*Ts/Ld))
	Iestbeta=0.9721356f*Iestbeta+0.042869f*(U1beta-Ebeta_out);
	
	IalphaError = Iestalpha -I1alpha;  //得出观察与实际的误差
    IbetaError = Iestbeta -I1beta;    //同上
	
	if (fabs(IalphaError) < E0)        //如果小于开关设定值就将滑模增益乘以误差与设定值的比
		Zalpha = Kslide*IalphaError/E0;  
    else if (IalphaError >= E0)   //如果大于开关设定值则将滑模增益赋给z
		Zalpha = Kslide;
    else if (IalphaError <= -E0) 
		Zalpha = -Kslide;
	
	if (fabs(IbetaError) < E0)        //如果小于开关设定值就将滑模增益乘以误差与设定值的比
		Zbeta = Kslide*IbetaError/E0;  
    else if (IbetaError >= E0)   //如果大于开关设定值则将滑模增益赋给z
		Zbeta = Kslide;
    else if (IbetaError <= -E0) 
		Zbeta = -Kslide;
	
	Ealpha_out = Ealpha_out + Kslf*(Zalpha-Ealpha_out); //v->Kslf滤波器增益
	Ebeta_out= Ebeta_out + Kslf*(Zbeta-Ebeta_out);
//	Ealpha_out = Zalpha; //v->Kslf滤波器增益
//	Ebeta_out= Zbeta;
	
	//自适应反电动势
	Ealpha=Integr_a;
	Ebeta=Integr_b;
	product1=est.we*Integr_a;
	product2=est.we*Integr_b;
	Integr_a+=((0-(Integr_a-Ealpha_out)*L_act)-product2)*0.0001f;
	Integr_b+=(product1-(Integr_b-Ebeta_out)*L_act)*0.0001f;

	if(E_amp<1)
	{
	E_amp=1;
	}
	
	E_amp=_sqrtf(Ealpha*Ealpha+Ebeta*Ebeta);
	mid_Eamp=1/E_amp;
	Ealpha_nor=-Ealpha*mid_Eamp;     //归一化
	Ebeta_nor=Ebeta*mid_Eamp;
	
	struPI_PLL.Output=PI_Regulator(Ealpha_nor*est.costhe,Ebeta_nor*est.sinthe,&struPI_PLL);
	
	est.the=est.the+tk*struPI_PLL.Output;  //积分器
	if(est.the>6.2831853)
	{
		est.the=est.the-6.2831853;
	}
	else if(est.the<0)
	{
		est.the=est.the+6.2831853;
	}
	if(flag==0)
	{
	 est.the=0;
	}
	est.sinthe=arm_sin_f32(est.the);
	est.costhe=arm_cos_f32(est.the);
	est.we=struPI_PLL.Output;
		
	return est;
}

struct Estimate_struct Sensorless_STSMO(float U1alpha,float U1beta,float I1alpha,float I1beta,char flag)
{

	static struct Estimate_struct est={0,0,0};
	float E_amp,mid_Eamp;
	float tk=0.0001;

	float Ealpha_last,Ebeta_last;
	static float Ealpha_last1,Ebeta_last1 = 0; //上一次滤波值
	float IalphaError,IbetaError;
	float Zalpha,Zbeta;
	static char fisrt_flag = 1;
	static float Ealpha_nor,Ebeta_nor;
	static float inter_a_st=0,inter_b_st=0;
	
//	Iestalpha+=(735.2941f*U1alpha-294.1176f*Iestalpha-735.2941f*Ealpha)*0.0001f;
//	Iestbeta+=(735.2941f*U1beta-294.1176f*Iestbeta-735.2941f*Ebeta)*0.0001f;
	
	Iestalpha=0.9721356f*Iestalpha+0.042869f*(U1alpha-Ealpha);  //增益 e^(-R*Ts/Ld),1/R*(1-e^(-R*Ts/Ld))
	Iestbeta=0.9721356f*Iestbeta+0.042869f*(U1beta-Ebeta);
	
	IalphaError = Iestalpha -I1alpha;  //得出观察与实际的误差
    IbetaError = Iestbeta -I1beta;    //同上
	
//开关函数 
    if (IalphaError >0)  
		Zalpha = 1;
    else if (IalphaError <0) 
		Zalpha = -1;
	else if (IalphaError==0)
		Zalpha =0;
	
	if (IbetaError >0)  
		Zbeta = 1;
    else if (IbetaError <0) 
		Zbeta = -1;
	else if (IbetaError==0)
		Zbeta =0;
	
	inter_a_st+=delta_st*l2_st*Zalpha*0.0001f;
	inter_b_st+=delta_st*l2_st*Zbeta*0.0001f;
	
	Ealpha=inter_a_st+delta_st*Zalpha*_sqrtf(IalphaError*IalphaError);
	Ebeta=inter_b_st+delta_st*Zbeta*_sqrtf(IbetaError*IbetaError);

	if(E_amp<1)
	{
	E_amp=1;
	}
	
	E_amp=_sqrtf(Ealpha*Ealpha+Ebeta*Ebeta);
	mid_Eamp=1/E_amp;
	Ealpha_nor=-Ealpha*mid_Eamp;     //归一化
	Ebeta_nor=Ebeta*mid_Eamp;
	
	struPI_PLL.Output=PI_Regulator(Ealpha_nor*est.costhe,Ebeta_nor*est.sinthe,&struPI_PLL);
	
	est.the=est.the+tk*struPI_PLL.Output;  //积分器
	if(est.the>6.2831853)
	{
		est.the=est.the-6.2831853;
	}
	else if(est.the<0)
	{
		est.the=est.the+6.2831853;
	}
	if(flag==0)
	{
	 est.the=0;
	}
	est.sinthe=arm_sin_f32(est.the);
	est.costhe=arm_cos_f32(est.the);
	est.we=struPI_PLL.Output;
		
	return est;
}

struct Estimate_struct Sensorless_NO(float U1alpha,float U1beta,float I1alpha,float I1beta,char flag)
{

	static struct Estimate_struct est={0,0,0};
	float tk=0.0001;
	static float Eta1=0,Eta2=0;
	static float x1_hat=0,x2_hat=0;
	float x1_hat_dot=0,x2_hat_dot=0;
	float err1=0;
	float cos_hat=0,sin_hat=0;
	
	err1=Psi_f*Psi_f-Eta1*Eta1-Eta2*Eta2;
	
	x1_hat_dot=U1alpha-R1*I1alpha+gamma_half*Eta1*err1;
	x2_hat_dot=U1beta-R1*I1beta+gamma_half*Eta2*err1;
	
	x1_hat+=x1_hat_dot*tk;
	x2_hat+=x2_hat_dot*tk;
	
	Eta1=x1_hat-Ld1*I1alpha;
	Eta2=x2_hat-Ld1*I1beta;
	
	cos_hat=Eta1/Psi_f;
	sin_hat=Eta2/Psi_f;
	
	struPI_PLL.Output=PI_Regulator(sin_hat*est.costhe,cos_hat*est.sinthe,&struPI_PLL);
	
	est.the=est.the+tk*struPI_PLL.Output;  //积分器
	if(est.the>6.2831853)
	{
		est.the=est.the-6.2831853;
	}
	else if(est.the<0)
	{
		est.the=est.the+6.2831853;
	}
	if(flag==0)
	{
	 est.the=0;
	}
	est.sinthe=arm_sin_f32(est.the);
	est.costhe=arm_cos_f32(est.the);
	est.we=struPI_PLL.Output;
		
	return est;
}

struct Estimate_struct Sensorless_SMOandSOGI(float U1alpha,float U1beta,float I1alpha,float I1beta,float speed_set,char flag)
{
	static struct Estimate_struct est={0,0,0};
	float E_amp,mid_Eamp;
	float tk=0.0001;
	
	float IalphaError,IbetaError;
	float Zalpha,Zbeta;
	
	float ef1,ef2;
	float e_nor1,e_nor2;
	float temp1,temp2;
	
	
	
	static char fisrt_flag = 1;
	static float Ealpha_nor,Ebeta_nor;
	
	static float Ualpha0,Ubeta0;
	
	float we_set=speed_set*0.20943951;//2*pi/30
	static float x_a,x_b;
	static float x_a_filter=0,x_b_filter=0;
	static float SOGI_ualfa_integral_2,SOGI_ualfa_integral_3 ;
	static float SOGI_ubeta_integral_2,SOGI_ubeta_integral_3 ;
	float err_we=0;

	Iestalpha=0.9721356f*Iestalpha+0.042869f*(U1alpha-Ealpha);  //增益 e^(-R*Ts/Ld),1/R*(1-e^(-R*Ts/Ld))
	Iestbeta=0.9721356f*Iestbeta+0.042869f*(U1beta-Ebeta);
	
	IalphaError = Iestalpha -I1alpha;  //得出观察与实际的误差
    IbetaError = Iestbeta -I1beta;    //同上
	
	if (fabs(IalphaError) < E0)        //如果小于开关设定值就将滑模增益乘以误差与设定值的比
		Zalpha = Kslide*IalphaError/E0;  
    else if (IalphaError >= E0)   //如果大于开关设定值则将滑模增益赋给z
		Zalpha = Kslide;
    else if (IalphaError <= -E0) 
		Zalpha = -Kslide;
	
	if (fabs(IbetaError) < E0)        //如果小于开关设定值就将滑模增益乘以误差与设定值的比
		Zbeta = Kslide*IbetaError/E0;  
    else if (IbetaError >= E0)   //如果大于开关设定值则将滑模增益赋给z
		Zbeta = Kslide;
    else if (IbetaError <= -E0) 
		Zbeta = -Kslide;
	
//	Ualpha0 = Ualpha0 + Kslf*(Zalpha-Ualpha0); //v->Kslf滤波器增益
//	Ubeta0 = Ubeta0 + Kslf*(Zbeta-Ubeta0);
//	Ealpha =Zalpha;
//	Ebeta =Zbeta;
	
//	err_we=fabs(we_set-est.we);
//	if(err_we<5)
//		k1_sogi=0.3;
//	else
//		k1_sogi=3;

	if(we_sogi_flag==0)
	{
//		x_a=(Zalpha - SOGI_ualfa_integral_2)*k1_sogi;
//		SOGI_ualfa_integral_2=SOGI_ualfa_integral_2+we_set*(x_a-SOGI_ualfa_integral_3*we_set)*0.0001f;
//		Ealpha = SOGI_ualfa_integral_2;
//		SOGI_ualfa_integral_3 = SOGI_ualfa_integral_3 +SOGI_ualfa_integral_2*0.0001f;
//		Ealpha_q=SOGI_ualfa_integral_3*we_set;
//		
//		x_b=(Zbeta - SOGI_ubeta_integral_2)*k1_sogi;
//		SOGI_ubeta_integral_2=SOGI_ubeta_integral_2+we_set*(x_b-SOGI_ubeta_integral_3*we_set)*0.0001f;
//		Ebeta = SOGI_ubeta_integral_2;
//		SOGI_ubeta_integral_3 = SOGI_ubeta_integral_3+SOGI_ubeta_integral_2*0.0001f;
//		Ebeta_q=SOGI_ubeta_integral_3*we_set;
		
		x_a=Zalpha - Ealpha;
		SOGI_ualfa_integral_2=SOGI_ualfa_integral_2+we_set*(x_a*k1_sogi-Ealpha_q)*0.0001f;
		Ealpha = SOGI_ualfa_integral_2;
		SOGI_ualfa_integral_3 = SOGI_ualfa_integral_3 +SOGI_ualfa_integral_2*0.0001f;
		Ealpha_q=SOGI_ualfa_integral_3*we_set;
		
		x_b=Zbeta - SOGI_ubeta_integral_2;
		SOGI_ubeta_integral_2=SOGI_ubeta_integral_2+we_set*(x_b*k1_sogi-Ebeta_q)*0.0001f;
		Ebeta = SOGI_ubeta_integral_2;
		SOGI_ubeta_integral_3 = SOGI_ubeta_integral_3+SOGI_ubeta_integral_2*0.0001f;
		Ebeta_q=SOGI_ubeta_integral_3*we_set;
	
	}
	else
	{
//		x_a=(Zalpha - SOGI_ualfa_integral_2)*k1_sogi;
//		SOGI_ualfa_integral_2=SOGI_ualfa_integral_2+est.we*(x_a-SOGI_ualfa_integral_3*est.we)*0.0001f;
//		Ealpha = SOGI_ualfa_integral_2;
//		SOGI_ualfa_integral_3 = SOGI_ualfa_integral_3 +SOGI_ualfa_integral_2*0.0001f;
//		Ealpha_q=SOGI_ualfa_integral_3*est.we;
//		
//		x_b=(Zbeta - SOGI_ubeta_integral_2)*k1_sogi;
//		SOGI_ubeta_integral_2=SOGI_ubeta_integral_2+est.we*(x_b-SOGI_ubeta_integral_3*est.we)*0.0001f;
//		Ebeta = SOGI_ubeta_integral_2;
//		SOGI_ubeta_integral_3 = SOGI_ubeta_integral_3 +SOGI_ubeta_integral_2*0.0001f;
//		Ebeta_q=SOGI_ubeta_integral_3*est.we;
		
		x_a=(Zalpha - SOGI_ualfa_integral_2);
		SOGI_ualfa_integral_2=SOGI_ualfa_integral_2+omega_e1*(x_a*k1_sogi-SOGI_ualfa_integral_3*omega_e1)*0.0001f;
		Ealpha = SOGI_ualfa_integral_2;
		SOGI_ualfa_integral_3 = SOGI_ualfa_integral_3 +SOGI_ualfa_integral_2*0.0001f;
		Ealpha_q=SOGI_ualfa_integral_3*omega_e1;
		
		ef1=-x_a*Ealpha_q*gamma1;
		e_nor1=1/(Ealpha*Ealpha+Ealpha_q*Ealpha_q);
		temp1=ef1*e_nor1*omega_e1;
		omega_e1=omega_e1+temp1*0.0001f;
//		omega_e1=fll_int1;
		
		watch1=ef1;
		watch2=temp1;
		watch3=fll_int1;
		watch4=omega_e1;
		
		x_b=(Zbeta - SOGI_ubeta_integral_2);
		SOGI_ubeta_integral_2=SOGI_ubeta_integral_2+omega_e2*(x_b*k1_sogi-SOGI_ubeta_integral_3*omega_e2)*0.0001f;
		Ebeta = SOGI_ubeta_integral_2;
		SOGI_ubeta_integral_3 = SOGI_ubeta_integral_3 +SOGI_ubeta_integral_2*0.0001f;
		Ebeta_q=SOGI_ubeta_integral_3*omega_e2;
		
		ef2=-x_b*Ebeta_q*gamma1;
		e_nor2=1/(Ebeta*Ebeta+Ebeta_q*Ebeta_q);
		temp2=ef2*e_nor2*omega_e2;
		omega_e2=omega_e2+temp2*0.0001f;
//		omega_e2=fll_int2;

	}

	E_error=Ealpha+Ebeta_q;
	
	Ealpha_p=0.5f*(Ealpha-Ebeta_q);
	Ebeta_p=0.5f*(Ealpha_q+Ebeta);
	
	if(E_amp<1)
	{
		E_amp=1;
	}
	if(positive_flag==1)
	{
		E_amp=_sqrtf(Ealpha_p*Ealpha_p+Ebeta_p*Ebeta_p);
		mid_Eamp=1/E_amp;
		Ealpha_nor=-Ealpha_p*mid_Eamp;     //归一化
		Ebeta_nor=Ebeta_p*mid_Eamp;
	}
	else
	{
		
		E_amp=_sqrtf(Ealpha*Ealpha+Ebeta*Ebeta);
		mid_Eamp=1/E_amp;
		Ealpha_nor=-Ealpha*mid_Eamp;     //归一化
		Ebeta_nor=Ebeta*mid_Eamp;
	}

	
	struPI_PLL.Output=PI_Regulator(Ealpha_nor*est.costhe,Ebeta_nor*est.sinthe,&struPI_PLL);

	est.the=est.the+tk*struPI_PLL.Output;  //积分器
	if(est.the>6.2831853)
	{
		est.the=est.the-6.2831853;
	}
	else if(est.the<0)
	{
		est.the=est.the+6.2831853;
	}
	if(flag==0)
	{
	 est.the=0;
	}
	est.sinthe=arm_sin_f32(est.the);
	est.costhe=arm_cos_f32(est.the);
	est.we=struPI_PLL.Output;
	
	return est;
}
struct Estimate_struct Sensorless_SMOandDSOGI(float U1alpha,float U1beta,float I1alpha,float I1beta,float speed_set,char flag)
{
	static struct Estimate_struct est={0,0,0};
	float E_amp,mid_Eamp;
	float tk=0.0001;
	
	float IalphaError,IbetaError;
	float Zalpha,Zbeta;
	float Ealpha_q0,Ebeta_q0;
	
	static char fisrt_flag = 1;
	static float Ealpha_nor,Ebeta_nor;
	
	float we_set=speed_set*0.20943951f;//2*pi/30
	float w_alpha,w_beta;
	static float x_a,x_b;
	static float x_a_filter=0,x_b_filter=0;
	static float SOGI_ualfa_integral_1,SOGI_ualfa_integral_2,SOGI_ualfa_integral_3, SOGI_ualfa_integral_4;
	static float SOGI_ubeta_integral_1,SOGI_ubeta_integral_2,SOGI_ubeta_integral_3,SOGI_ubeta_integral_4;
	float err_we=0;
	
	float ef,ef1,ef2;
	float e_nor,e_nor1,e_nor2;
	float temp,temp1,temp2;
	
	float x_a1,x_b1;
	static float ualfa_q_integral_2,ualfa_q_integral_3 ;
	static float ubeta_q_integral_2,ubeta_q_integral_3 ;

	Iestalpha=0.9721356f*Iestalpha+0.042869f*(U1alpha-Ealpha0);  //增益 e^(-R*Ts/Ld),1/R*(1-e^(-R*Ts/Ld))
	Iestbeta=0.9721356f*Iestbeta+0.042869f*(U1beta-Ebeta0);
	
	IalphaError = Iestalpha -I1alpha;  //得出观察与实际的误差
    IbetaError = Iestbeta -I1beta;    //同上
	
	if (fabs(IalphaError) < E0)        //如果小于开关设定值就将滑模增益乘以误差与设定值的比
		Zalpha = Kslide*IalphaError/E0;  
    else if (IalphaError >= E0)   //如果大于开关设定值则将滑模增益赋给z
		Zalpha = Kslide;
    else if (IalphaError <= -E0) 
		Zalpha = -Kslide;
	
	if (fabs(IbetaError) < E0)        //如果小于开关设定值就将滑模增益乘以误差与设定值的比
		Zbeta = Kslide*IbetaError/E0;  
    else if (IbetaError >= E0)   //如果大于开关设定值则将滑模增益赋给z
		Zbeta = Kslide;
    else if (IbetaError <= -E0) 
		Zbeta = -Kslide;
	
	Ealpha0 = Ealpha0 + Kslf*(Zalpha-Ealpha0); //v->Kslf滤波器增益
	Ebeta0 = Ebeta0 + Kslf*(Zbeta-Ebeta0);


//开关函数 
//    if (IalphaError >0)  
//		Zalpha = Kslide;
//    else if (IalphaError <0) 
//		Zalpha = -Kslide;
//	else if (IalphaError==0)
//		Zalpha =0;
//	
//	if (IbetaError >0)  
//		Zbeta = Kslide;
//    else if (IbetaError <0) 
//		Zbeta = -Kslide;
//	else if (IbetaError==0)
//		Zbeta =0;
	
	
	//选择谐振频率是给定值还是估计值
	if(we_sogi_flag==1)
	{

		x_a=Ealpha0 - SOGI_ualfa_integral_2-SOGI_ualfa_integral_4; //直接用Zalpha效果不好，Ealpha_q有直流偏置
		SOGI_ualfa_integral_2 += omega_e*(x_a*k1_sogi-Ealpha_q)*0.0001f;
		SOGI_ualfa_integral_3 += SOGI_ualfa_integral_2*0.0001f;
		SOGI_ualfa_integral_4 += x_a*kp_sogi*omega_e*0.0001f;
		Ealpha = SOGI_ualfa_integral_2;
		Ealpha_q=SOGI_ualfa_integral_3*omega_e;
		
		x_b=Ebeta0 - SOGI_ubeta_integral_2-SOGI_ubeta_integral_4;
		SOGI_ubeta_integral_2 += omega_e*(x_b*k1_sogi-Ebeta_q)*0.0001f;
		SOGI_ubeta_integral_3 += SOGI_ubeta_integral_2*0.0001f;
		SOGI_ualfa_integral_4 += x_b*kp_sogi*omega_e*0.0001f;
		Ebeta = SOGI_ubeta_integral_2;
		Ebeta_q=SOGI_ubeta_integral_3*omega_e;
		
		ef=-(x_a*Ealpha_q+x_b*Ebeta_q);
		e_nor=2/(Ealpha*Ealpha+Ealpha_q*Ealpha_q+Ebeta*Ebeta+Ebeta_q*Ebeta_q);
		
		temp=ef*gamma1*e_nor*k_fll*omega_e;
		omega_e=omega_e+temp*0.0001f;

	}
	else
	{
		
		//增加第三条积分支路 系数为k2_sogi
		x_a=Ealpha0 - SOGI_ualfa_integral_2-SOGI_ualfa_integral_4; //直接用Zalpha效果不好，Ealpha_q有直流偏置
		SOGI_ualfa_integral_2 += we_set*(x_a*k1_sogi-SOGI_ualfa_integral_3*we_set)*0.0001f;
		SOGI_ualfa_integral_3 += SOGI_ualfa_integral_2*0.0001f;
		SOGI_ualfa_integral_4 += x_a*kp_sogi*we_set*0.0001f;
		Ealpha = SOGI_ualfa_integral_2;
		Ealpha_q=SOGI_ualfa_integral_3*we_set;
		
		x_b=Ebeta0 - SOGI_ubeta_integral_2-SOGI_ubeta_integral_4;
		SOGI_ubeta_integral_2 += we_set*(x_b*k1_sogi-SOGI_ubeta_integral_3*we_set)*0.0001f;
		SOGI_ubeta_integral_3 += SOGI_ubeta_integral_2*0.0001f;
		SOGI_ualfa_integral_4 += x_b*kp_sogi*we_set*0.0001f;
		Ebeta = SOGI_ubeta_integral_2;
		Ebeta_q=SOGI_ubeta_integral_3*we_set;
		
		
		
		// CSOGI 	
//		x_a=(Ealpha0 - SOGI_ualfa_integral_3)*k1_sogi-SOGI_ualfa_integral_2*we_set;
//		SOGI_ualfa_integral_1 += x_a*we_set*0.0001f;
//		SOGI_ualfa_integral_2 += SOGI_ualfa_integral_1*0.0001f;
//		SOGI_ualfa_integral_3 += ((SOGI_ualfa_integral_1-SOGI_ualfa_integral_3)*k2_sogi-Ealpha_q)*we_set*0.0001f;
//		SOGI_ualfa_integral_4 += SOGI_ualfa_integral_3*0.0001f;
//		Ealpha = SOGI_ualfa_integral_3;
//		Ealpha_q = SOGI_ualfa_integral_4*we_set;
//		
//		x_b=(Ebeta0 - SOGI_ubeta_integral_3)*k1_sogi-SOGI_ubeta_integral_2*we_set;
//		SOGI_ubeta_integral_1 += x_b*we_set*0.0001f;
//		SOGI_ubeta_integral_2 += SOGI_ubeta_integral_1*0.0001f;
//		SOGI_ubeta_integral_3 += ((SOGI_ubeta_integral_1-SOGI_ubeta_integral_3)*k2_sogi-Ebeta_q)*we_set*0.0001f;
//		SOGI_ubeta_integral_4 += SOGI_ubeta_integral_3*0.0001f;
//		Ebeta = SOGI_ubeta_integral_3;
//		Ebeta_q = SOGI_ubeta_integral_4*we_set; 
	}

//两个SOGI串联抑制直流分量	
//	x_a=(Ealpha0 - SOGI_ualfa_integral_2)*k1_sogi;
//	SOGI_ualfa_integral_2=SOGI_ualfa_integral_2+w0*(x_a-SOGI_ualfa_integral_3*w0)*0.0001f;
//	Ealpha = SOGI_ualfa_integral_2;
//	SOGI_ualfa_integral_3 = SOGI_ualfa_integral_3 +SOGI_ualfa_integral_2*0.0001f;
//	Ealpha_q0=SOGI_ualfa_integral_3*w0;
//	
//	x_a1=(Ealpha_q0-ualfa_q_integral_2)*k2_sogi;
//	ualfa_q_integral_2=ualfa_q_integral_2+w0*(x_a1-ualfa_q_integral_3*w0)*0.0001f;
//	Ealpha_q=ualfa_q_integral_2;
//	ualfa_q_integral_3 = ualfa_q_integral_3 +ualfa_q_integral_2*0.0001f;
//	
//	x_b=(Ebeta0 - SOGI_ubeta_integral_2)*k1_sogi;
//	SOGI_ubeta_integral_2=SOGI_ubeta_integral_2+w0*(x_b-SOGI_ubeta_integral_3*w0)*0.0001f;
//	Ebeta = SOGI_ubeta_integral_2;
//	SOGI_ubeta_integral_3 = SOGI_ubeta_integral_3 +SOGI_ubeta_integral_2*0.0001f;
//	Ebeta_q0=SOGI_ubeta_integral_3*w0;
//	
//	x_b1=(Ebeta_q0-ubeta_q_integral_2)*k2_sogi;
//	ubeta_q_integral_2=ubeta_q_integral_2+w0*(x_b1-ubeta_q_integral_3*w0)*0.0001f;
//	Ebeta_q=ubeta_q_integral_2;
//	ubeta_q_integral_3 = ubeta_q_integral_3 +ubeta_q_integral_2*0.0001f;

/*
// CSOGI 	
	x_a=(Zalpha - SOGI_ualfa_integral_3)*k1_sogi-SOGI_ualfa_integral_2*w0;
	SOGI_ualfa_integral_1 += x_a*w0*0.0001f;
	SOGI_ualfa_integral_2 += SOGI_ualfa_integral_1*0.0001f;
	SOGI_ualfa_integral_3 += ((SOGI_ualfa_integral_1-SOGI_ualfa_integral_3)*k2_sogi-Ealpha_q)*w0*0.0001f;
	SOGI_ualfa_integral_4 += SOGI_ualfa_integral_3*0.0001f;
	Ealpha = SOGI_ualfa_integral_3;
	Ealpha_q = SOGI_ualfa_integral_4*w0;
	
	x_b=(Zalpha - SOGI_ubeta_integral_3)*k1_sogi-SOGI_ubeta_integral_2*w0;
	SOGI_ubeta_integral_1 += x_b*w0*0.0001f;
	SOGI_ubeta_integral_2 += SOGI_ubeta_integral_1*0.0001f;
	SOGI_ubeta_integral_3 += ((SOGI_ubeta_integral_1-SOGI_ubeta_integral_3)*k2_sogi-Ebeta_q)*w0*0.0001f;
	SOGI_ubeta_integral_4 += SOGI_ubeta_integral_3*0.0001f;
	Ebeta = SOGI_ubeta_integral_3;
	Ebeta_q = SOGI_ubeta_integral_4*w0;   
*/
	
	E_error=Ealpha+Ebeta_q;
	
	Ealpha_p=0.5f*(Ealpha-Ebeta_q);
	Ebeta_p=0.5f*(Ealpha_q+Ebeta);
	
	if(E_amp<1)
	{
		E_amp=1;
	}
	if(positive_flag==1)
	{
		E_amp=_sqrtf(Ealpha_p*Ealpha_p+Ebeta_p*Ebeta_p);
		mid_Eamp=1/E_amp;
		Ealpha_nor=-Ealpha_p*mid_Eamp;     //归一化
		Ebeta_nor=Ebeta_p*mid_Eamp;
	}
	else
	{
		
		E_amp=_sqrtf(Ealpha*Ealpha+Ebeta*Ebeta);
		mid_Eamp=1/E_amp;
		Ealpha_nor=-Ealpha*mid_Eamp;     //归一化
		Ebeta_nor=Ebeta*mid_Eamp;
	}

	
	struPI_PLL.Output=PI_Regulator(Ealpha_nor*est.costhe,Ebeta_nor*est.sinthe,&struPI_PLL);

	est.the=est.the+tk*struPI_PLL.Output;  //积分器
	if(est.the>6.2831853)
	{
		est.the=est.the-6.2831853;
	}
	else if(est.the<0)
	{
		est.the=est.the+6.2831853;
	}
	if(flag==0)
	{
	 est.the=0;
	}
	est.sinthe=arm_sin_f32(est.the);
	est.costhe=arm_cos_f32(est.the);
	est.we=struPI_PLL.Output;
	
	return est;
}

struct Estimate_struct Sensorless_STSMOandDSOGI(float U1alpha,float U1beta,float I1alpha,float I1beta,float speed_set,char flag)
{
	static struct Estimate_struct est={0,0,0};
	float E_amp,mid_Eamp;
	float tk=0.0001;
	
	float IalphaError,IbetaError;
	float Zalpha,Zbeta;
	float Ealpha_q0,Ebeta_q0;
	
	
	static char fisrt_flag = 1;
	static float Ealpha_nor,Ebeta_nor;
	
	float we_set=speed_set*0.20943951;//2*pi/30
	float w0=0;
	static float x_a,x_b;
	static float x_a_filter=0,x_b_filter=0;
	static float SOGI_ualfa_integral_2,SOGI_ualfa_integral_3 ;
	static float SOGI_ubeta_integral_2,SOGI_ubeta_integral_3 ;
	float err_we=0;
	
	float x_a1,x_b1;
	static float ualfa_q_integral_2,ualfa_q_integral_3 ;
	static float ubeta_q_integral_2,ubeta_q_integral_3 ;
	
	static float inter_a_st=0,inter_b_st=0;

	
	Iestalpha=0.9721356f*Iestalpha+0.042869f*(U1alpha-Ealpha0);  //增益 e^(-R*Ts/Ld),1/R*(1-e^(-R*Ts/Ld))
	Iestbeta=0.9721356f*Iestbeta+0.042869f*(U1beta-Ebeta0);
	
	IalphaError = Iestalpha -I1alpha;  //得出观察与实际的误差
    IbetaError = Iestbeta -I1beta;    //同上
	
//开关函数 
    if (IalphaError >0)  
		Zalpha = 1;
    else if (IalphaError <0) 
		Zalpha = -1;
	else if (IalphaError==0)
		Zalpha =0;
	
	if (IbetaError >0)  
		Zbeta = 1;
    else if (IbetaError <0) 
		Zbeta = -1;
	else if (IbetaError==0)
		Zbeta =0;
	
	inter_a_st+=delta_st*l2_st*Zalpha*0.0001f;
	inter_b_st+=delta_st*l2_st*Zbeta*0.0001f;
	
	Ealpha0=inter_a_st+delta_st*Zalpha*_sqrtf(IalphaError*IalphaError);
	Ebeta0=inter_b_st+delta_st*Zbeta*_sqrtf(IbetaError*IbetaError);
	
	if(we_sogi_flag==1)
	{
		w0=est.we;
	}
	else
	{
		w0=we_set;
	}
	
	x_a=(Ealpha0 - SOGI_ualfa_integral_2)*k1_sogi;
	SOGI_ualfa_integral_2=SOGI_ualfa_integral_2+w0*(x_a-SOGI_ualfa_integral_3*w0)*0.0001f;
	Ealpha = SOGI_ualfa_integral_2;
	SOGI_ualfa_integral_3 = SOGI_ualfa_integral_3 +SOGI_ualfa_integral_2*0.0001f;
	Ealpha_q0=SOGI_ualfa_integral_3*w0;
	
	x_a1=(Ealpha_q0-ualfa_q_integral_2)*k2_sogi;
	ualfa_q_integral_2=ualfa_q_integral_2+w0*(x_a1-ualfa_q_integral_3*w0)*0.0001f;
	Ealpha_q=ualfa_q_integral_2;
	ualfa_q_integral_3 = ualfa_q_integral_3 +ualfa_q_integral_2*0.0001f;
	
	x_b=(Ebeta0 - SOGI_ubeta_integral_2)*k1_sogi;
	SOGI_ubeta_integral_2=SOGI_ubeta_integral_2+w0*(x_b-SOGI_ubeta_integral_3*w0)*0.0001f;
	Ebeta = SOGI_ubeta_integral_2;
	SOGI_ubeta_integral_3 = SOGI_ubeta_integral_3 +SOGI_ubeta_integral_2*0.0001f;
	Ebeta_q0=SOGI_ubeta_integral_3*w0;
	
	x_b1=(Ebeta_q0-ubeta_q_integral_2)*k2_sogi;
	ubeta_q_integral_2=ubeta_q_integral_2+w0*(x_b1-ubeta_q_integral_3*w0)*0.0001f;
	Ebeta_q=ubeta_q_integral_2;
	ubeta_q_integral_3 = ubeta_q_integral_3 +ubeta_q_integral_2*0.0001f;

	E_error=Ealpha+Ebeta_q;
	
	Ealpha_p=0.5f*(Ealpha-Ebeta_q);
	Ebeta_p=0.5f*(Ealpha_q+Ebeta);
	if(E_amp<1)
	{
		E_amp=1;
	}
	if(positive_flag==1)
	{
		E_amp=_sqrtf(Ealpha_p*Ealpha_p+Ebeta_p*Ebeta_p);
		mid_Eamp=1/E_amp;
		Ealpha_nor=-Ealpha_p*mid_Eamp;     //归一化
		Ebeta_nor=Ebeta_p*mid_Eamp;
	}
	else
	{
		
		E_amp=_sqrtf(Ealpha*Ealpha+Ebeta*Ebeta);
		mid_Eamp=1/E_amp;
		Ealpha_nor=-Ealpha*mid_Eamp;     //归一化
		Ebeta_nor=Ebeta*mid_Eamp;
	}

	
	struPI_PLL.Output=PI_Regulator(Ealpha_nor*est.costhe,Ebeta_nor*est.sinthe,&struPI_PLL);

	est.the=est.the+tk*struPI_PLL.Output;  //积分器
	if(est.the>6.2831853)
	{
		est.the=est.the-6.2831853;
	}
	else if(est.the<0)
	{
		est.the=est.the+6.2831853;
	}
	if(flag==0)
	{
	 est.the=0;
	}
	est.sinthe=arm_sin_f32(est.the);
	est.costhe=arm_cos_f32(est.the);
	est.we=struPI_PLL.Output;
	
	return est;
}
struct Estimate_struct Sensorless_SOGI_Psi(float U1alpha,float U1beta,float I1alpha,float I1beta,float speed_set,char flag)
{
	static struct Estimate_struct est={0,0,0};
	float E_amp,mid_Eamp;
	float tk=0.0001;
	
	float IalphaError,IbetaError;
	float Zalpha,Zbeta;
	
	static char fisrt_flag = 1;
	static float alpha_nor,beta_nor;
	
	float we_set=speed_set*0.20943951;//2*pi/30
	float x_a,x_b;
	static float x_a_filter=0,x_b_filter=0;
	static float SOGI_ualfa_integral_2,SOGI_ualfa_integral_3 ;
	static float SOGI_ubeta_integral_2,SOGI_ubeta_integral_3 ;

	Iestalpha=0.9721356f*Iestalpha+0.042869f*(U1alpha-Ealpha);  //增益 e^(-R*Ts/Ld),1/R*(1-e^(-R*Ts/Ld))
	Iestbeta=0.9721356f*Iestbeta+0.042869f*(U1beta-Ebeta);
	
	IalphaError = Iestalpha -I1alpha;  //得出观察与实际的误差
    IbetaError = Iestbeta -I1beta;    //同上
	
	if (fabs(IalphaError) < E0)        //如果小于开关设定值就将滑模增益乘以误差与设定值的比
		Zalpha = Kslide*IalphaError/E0;  
    else if (IalphaError >= E0)   //如果大于开关设定值则将滑模增益赋给z
		Zalpha = Kslide;
    else if (IalphaError <= -E0) 
		Zalpha = -Kslide;
	
	if (fabs(IbetaError) < E0)        //如果小于开关设定值就将滑模增益乘以误差与设定值的比
		Zbeta = Kslide*IbetaError/E0;  
    else if (IbetaError >= E0)   //如果大于开关设定值则将滑模增益赋给z
		Zbeta = Kslide;
    else if (IbetaError <= -E0) 
		Zbeta = -Kslide;
	
	x_a=(Zalpha - SOGI_ualfa_integral_2)*k1_sogi;
	SOGI_ualfa_integral_2=SOGI_ualfa_integral_2+we_set*(x_a-SOGI_ualfa_integral_3*we_set)*0.0001f;
	Ealpha = SOGI_ualfa_integral_2;
	SOGI_ualfa_integral_3 = SOGI_ualfa_integral_3 +SOGI_ualfa_integral_2*0.0001f;
	
	Psi_alpha=SOGI_ualfa_integral_3*we_set;
//	x_a_filter=x_a_filter+0.02*(k_test*x_a-x_a_filter);
//	Psi_alpha=SOGI_ualfa_integral_3*we_set-x_a_filter;
	
	x_b=(Zbeta - SOGI_ubeta_integral_2)*k1_sogi;
	SOGI_ubeta_integral_2=SOGI_ubeta_integral_2+we_set*(x_b-SOGI_ubeta_integral_3*we_set)*0.0001f;
	Ebeta = SOGI_ubeta_integral_2;
	SOGI_ubeta_integral_3 = SOGI_ubeta_integral_3 +SOGI_ubeta_integral_2*0.0001f;
	
	Psi_beta=SOGI_ubeta_integral_3*we_set;
//	x_b_filter=x_b_filter+0.02*(k_test*x_b-x_b_filter);
//	Psi_beta=SOGI_ubeta_integral_3*we_set-x_b_filter;
	
//	watch1=Psi_alpha;
//	watch2=Psi_beta;
//	watch3=k_test*x_a;
//	watch4=x_a_filter;
	
	
	if(E_amp<1)
	{
		E_amp=1;
	}
	
	E_amp=_sqrtf(Psi_alpha*Psi_alpha+Psi_beta*Psi_beta);
	mid_Eamp=1/E_amp;
	alpha_nor=Psi_alpha*mid_Eamp;     //归一化
	beta_nor=Psi_beta*mid_Eamp;
	
	struPI_PLL.Output=PI_Regulator(beta_nor*est.costhe,alpha_nor*est.sinthe,&struPI_PLL);

	est.the=est.the+tk*struPI_PLL.Output;  //积分器
	if(est.the>6.2831853)
	{
		est.the=est.the-6.2831853;
	}
	else if(est.the<0)
	{
		est.the=est.the+6.2831853;
	}
	if(flag==0)
	{
	 est.the=0;
	}
	est.sinthe=arm_sin_f32(est.the);
	est.costhe=arm_cos_f32(est.the);
	est.we=struPI_PLL.Output;
	
	return est;
}

struct Estimate_struct Sensorless_HSMO(float U1alpha,float U1beta,float I1alpha,float I1beta,char flag)
{

	static struct Estimate_struct est={0,0,0};
	float E_amp,mid_Eamp;
	float tk=0.0001;
	float Ld1_reci;
	float L_err;
	float Ialpha_mid;
	float Ealpha_mid;

	static float Ealpha_last1,Ebeta_last1 = 0; //上一次滤波值
	float IalphaError,IbetaError;
	float Zalpha,Zbeta;
	static char fisrt_flag = 1;
	static float Ealpha_nor,Ebeta_nor;
	
	Ld1_reci=1/Ld1;
	L_err=Ld1-Lq1;

	Ialpha_mid=Iestalpha;
	
	Iestalpha+=0.0001f*Ld1_reci*(U1alpha-R1*Iestalpha-est.we*L_err*Iestbeta-Ealpha-l1*Zalpha);
	Iestbeta+=0.0001f*Ld1_reci*(U1beta-R1*Iestbeta+est.we*L_err*Ialpha_mid-Ebeta-l1*Zbeta);
	
//	Iestalpha+=0.0001f*(619.195f*U1alpha-318.885f*Iestalpha+est.we*0.4455f*Iestbeta-619.195f*Ealpha-619.195f*l1*Zalpha);
//	Iestbeta+=0.0001f*(619.195f*U1beta-318.885f*Iestbeta-est.we*0.4455f*Ialpha_mid-619.195f*Ebeta-619.195f*l1*Zbeta);
		
//	Iestalpha+=0.0001f*(619.195f*U1alpha-318.885f*Iestalpha-619.195f*Ealpha-619.195f*l1*Zalpha);
//	Iestbeta+=0.0001f*(619.195f*U1beta-318.885f*Iestbeta-619.195f*Ebeta-619.195f*l1*Zbeta);

	IalphaError = Iestalpha -I1alpha;  //得出观察与实际的误差
    IbetaError = Iestbeta -I1beta;    //同上
	
//开关函数 
    if (IalphaError >0)  
		Zalpha = 1;
    else if (IalphaError <0) 
		Zalpha = -1;
	else if (IalphaError==0)
		Zalpha =0;
	
	if (IbetaError >0)  
		Zbeta = 1;
    else if (IbetaError <0) 
		Zbeta = -1;
	else if (IbetaError==0)
		Zbeta =0;
	
	Ealpha_mid=Ealpha;
	Ealpha+=0.0001f*(Ld1_reci*m1*Zalpha-est.we*Ebeta);
	Ebeta+=0.0001f*(Ld1_reci*m1*Zbeta+est.we*Ealpha_mid);

	if(E_amp<1)
	{
	E_amp=1;
	}
	
	E_amp=_sqrtf(Ealpha*Ealpha+Ebeta*Ebeta);
	mid_Eamp=1/E_amp;
	Ealpha_nor=-Ealpha*mid_Eamp;     //归一化
	Ebeta_nor=Ebeta*mid_Eamp;
	
	struPI_PLL.Output=PI_Regulator(Ealpha_nor*est.costhe,Ebeta_nor*est.sinthe,&struPI_PLL);
	
	est.the=est.the+tk*struPI_PLL.Output;  //积分器
	if(est.the>6.2831853)
	{
		est.the=est.the-6.2831853;
	}
	else if(est.the<0)
	{
		est.the=est.the+6.2831853;
	}
	if(flag==0)
	{
	 est.the=0;
	}
	est.sinthe=arm_sin_f32(est.the);
	est.costhe=arm_cos_f32(est.the);
	est.we=struPI_PLL.Output;
		
	return est;
}

struct Estimate_struct Sensorless_HSMO_CSOGI(float U1alpha,float U1beta,float I1alpha,float I1beta,float speed_set,char flag)
{

	static struct Estimate_struct est={0,0,0};
	float E_amp,mid_Eamp;
	float tk=0.0001;
	float Ld1_reci;
	float L_err;
	float Ialpha_mid;
	float Ealpha_mid;
	float we_set=speed_set*0.20943951f;//2*pi/30
	float w0=0;
	float Ealpha_mid0;
	static float x_a,x_b;
	static float SOGI_ualfa_integral_1,SOGI_ualfa_integral_2,SOGI_ualfa_integral_3, SOGI_ualfa_integral_4;
	static float SOGI_ubeta_integral_1,SOGI_ubeta_integral_2,SOGI_ubeta_integral_3,SOGI_ubeta_integral_4;

	static float Ealpha_last1,Ebeta_last1 = 0; //上一次滤波值
	float IalphaError,IbetaError;
	float Zalpha,Zbeta;
	static float Ealpha1,Ebeta1;
	static char fisrt_flag = 1;
	static float Ealpha_nor,Ebeta_nor;
	
	Ld1_reci=1/Ld1;
	L_err=Ld1-Lq1;

	Ialpha_mid=Iestalpha;
	
	Iestalpha+=0.0001f*Ld1_reci*(U1alpha-R1*Iestalpha-est.we*L_err*Iestbeta-Ealpha1-l1*Ealpha0);
	Iestbeta+=0.0001f*Ld1_reci*(U1beta-R1*Iestbeta+est.we*L_err*Ialpha_mid-Ebeta1-l1*Ebeta0);
	
//	Iestalpha+=0.0001f*(619.195f*U1alpha-318.885f*Iestalpha+est.we*0.4455f*Iestbeta-619.195f*Ealpha-619.195f*l1*Zalpha);
//	Iestbeta+=0.0001f*(619.195f*U1beta-318.885f*Iestbeta-est.we*0.4455f*Ialpha_mid-619.195f*Ebeta-619.195f*l1*Zbeta);
		
//	Iestalpha+=0.0001f*(619.195f*U1alpha-318.885f*Iestalpha-619.195f*Ealpha-619.195f*l1*Zalpha);
//	Iestbeta+=0.0001f*(619.195f*U1beta-318.885f*Iestbeta-619.195f*Ebeta-619.195f*l1*Zbeta);

	IalphaError = Iestalpha -I1alpha;  //得出观察与实际的误差
    IbetaError = Iestbeta -I1beta;    //同上
	
//开关函数 
//    if (IalphaError >0)  
//		Zalpha = 1;
//    else if (IalphaError <0) 
//		Zalpha = -1;
//	else if (IalphaError==0)
//		Zalpha =0;
//	
//	if (IbetaError >0)  
//		Zbeta = 1;
//    else if (IbetaError <0) 
//		Zbeta = -1;
//	else if (IbetaError==0)
//		Zbeta =0;

	if (fabs(IalphaError) < E0)        //如果小于开关设定值就将滑模增益乘以误差与设定值的比
		Zalpha = Kslide*IalphaError/E0;  
	else if (IalphaError >= E0)   //如果大于开关设定值则将滑模增益赋给z
		Zalpha = Kslide;
	else if (IalphaError <= -E0) 
		Zalpha = -Kslide;

	if (fabs(IbetaError) < E0)        //如果小于开关设定值就将滑模增益乘以误差与设定值的比
		Zbeta = Kslide*IbetaError/E0;  
	else if (IbetaError >= E0)   //如果大于开关设定值则将滑模增益赋给z
		Zbeta = Kslide;
	else if (IbetaError <= -E0) 
		Zbeta = -Kslide;
	
	Ealpha_mid0=Ealpha0;
	Ealpha0+=0.0001f*(Ld1_reci*m1*Zalpha-est.we*Ebeta0);
	Ebeta0+=0.0001f*(Ld1_reci*m1*Zbeta+est.we*Ealpha_mid);
	
//	Ealpha1 = Ealpha1 + Kslf*(Ealpha0-Ealpha1); //v->Kslf滤波器增益
//	Ebeta1 = Ebeta1 + Kslf*(Ebeta0-Ebeta1);
	
	
	//选择谐振频率是给定值还是估计值
	if(we_sogi_flag==1)
	{
		w0=est.we;
	}
	else
	{
		w0=we_set;
	}
	

//增加第三条积分支路 系数为kp_sogi
	x_a=Ealpha0 - SOGI_ualfa_integral_2-SOGI_ualfa_integral_4;
	SOGI_ualfa_integral_2 += w0*(x_a*k1_sogi-SOGI_ualfa_integral_3*w0)*0.0001f;
	SOGI_ualfa_integral_3 += SOGI_ualfa_integral_2*0.0001f;
	SOGI_ualfa_integral_4 += x_a*kp_sogi*0.0001f;
	Ealpha = SOGI_ualfa_integral_2;
	Ealpha_q=SOGI_ualfa_integral_3*w0;
	
	x_b=Ebeta0 - SOGI_ubeta_integral_2-SOGI_ubeta_integral_4;
	SOGI_ubeta_integral_2 += w0*(x_b*k1_sogi-SOGI_ubeta_integral_3*w0)*0.0001f;
	SOGI_ubeta_integral_3 += SOGI_ubeta_integral_2*0.0001f;
	SOGI_ualfa_integral_4 += x_b*kp_sogi*0.0001f;
	Ebeta = SOGI_ubeta_integral_2;
	Ebeta_q=SOGI_ubeta_integral_3*w0;

/*
// CSOGI 	
	x_a=(Ealpha1 - SOGI_ualfa_integral_3)*k1_sogi-SOGI_ualfa_integral_2*w0;
	SOGI_ualfa_integral_1 += x_a*w0*0.0001f;
	SOGI_ualfa_integral_2 += SOGI_ualfa_integral_1*0.0001f;
	SOGI_ualfa_integral_3 += ((SOGI_ualfa_integral_1-SOGI_ualfa_integral_3)*k2_sogi-Ealpha_q)*w0*0.0001f;
	SOGI_ualfa_integral_4 += SOGI_ualfa_integral_3*0.0001f;
	Ealpha = SOGI_ualfa_integral_3;
	Ealpha_q = SOGI_ualfa_integral_4*w0;
	
	x_b=(Ebeta1 - SOGI_ubeta_integral_3)*k1_sogi-SOGI_ubeta_integral_2*w0;
	SOGI_ubeta_integral_1 += x_b*w0*0.0001f;
	SOGI_ubeta_integral_2 += SOGI_ubeta_integral_1*0.0001f;
	SOGI_ubeta_integral_3 += ((SOGI_ubeta_integral_1-SOGI_ubeta_integral_3)*k2_sogi-Ebeta_q)*w0*0.0001f;
	SOGI_ubeta_integral_4 += SOGI_ubeta_integral_3*0.0001f;
	Ebeta = SOGI_ubeta_integral_3;
	Ebeta_q = SOGI_ubeta_integral_4*w0;   
*/

	E_error=Ealpha+Ebeta_q;
	
	Ealpha_p=0.5f*(Ealpha-Ebeta_q);
	Ebeta_p=0.5f*(Ealpha_q+Ebeta);

	if(E_amp<1)
	{
	E_amp=1;
	}
	
	if(positive_flag==1)
	{
		E_amp=_sqrtf(Ealpha_p*Ealpha_p+Ebeta_p*Ebeta_p);
		mid_Eamp=1/E_amp;
		Ealpha_nor=-Ealpha_p*mid_Eamp;     //归一化
		Ebeta_nor=Ebeta_p*mid_Eamp;
	}
	else
	{
		E_amp=_sqrtf(Ealpha*Ealpha+Ebeta*Ebeta);
		mid_Eamp=1/E_amp;
		Ealpha_nor=-Ealpha*mid_Eamp;     //归一化
		Ebeta_nor=Ebeta*mid_Eamp;
	}
	
//	E_amp=_sqrtf(Ealpha*Ealpha+Ebeta*Ebeta);
//	mid_Eamp=1/E_amp;
//	Ealpha_nor=-Ealpha*mid_Eamp;     //归一化
//	Ebeta_nor=Ebeta*mid_Eamp;
	
	struPI_PLL.Output=PI_Regulator(Ealpha_nor*est.costhe,Ebeta_nor*est.sinthe,&struPI_PLL);
	
	est.the=est.the+tk*struPI_PLL.Output;  //积分器
	if(est.the>6.2831853)
	{
		est.the=est.the-6.2831853;
	}
	else if(est.the<0)
	{
		est.the=est.the+6.2831853;
	}
	if(flag==0)
	{
	 est.the=0;
	}
	est.sinthe=arm_sin_f32(est.the);
	est.costhe=arm_cos_f32(est.the);
	est.we=struPI_PLL.Output;
		
	return est;
}
struct Estimate_struct Sensorless_ActiveFlux(float U1alpha,float U1beta,float I1alpha,float I1beta,float speed_set,char flag)
{

	static struct Estimate_struct est={0,0,0};
	float E_amp,mid_Eamp;
	float tk=0.0001;
	float Ld1_reci;
	float Lq1_reci;

	float we_set=speed_set*0.20943951f;//2*pi/30
	float w0=0;
	float ef,ef1,ef2;
	float e_nor,e_nor1,e_nor2;
	float temp,temp1,temp2;
	
	float fluxs_alpha_dot,fluxs_beta_dot;
	static float Ialpha_est,Ibeta_est;
	static float fluxs_alpha,fluxs_beta;
	
	float flux_d,flux_q;
	float Id_est,Iq_est;
	
	static float x_a,x_b;
	static float SOGI_ualfa_integral_1,SOGI_ualfa_integral_2,SOGI_ualfa_integral_3, SOGI_ualfa_integral_4;
	static float SOGI_ubeta_integral_1,SOGI_ubeta_integral_2,SOGI_ubeta_integral_3,SOGI_ubeta_integral_4;

	static float Ealpha_last1,Ebeta_last1 = 0; //上一次滤波值
	float IalphaError,IbetaError;
	float Zalpha,Zbeta;
	static float Ealpha1,Ebeta1;
	static char fisrt_flag = 1;
	static float Ealpha_nor,Ebeta_nor;

	Ld1_reci=1/Ld1;
	Lq1_reci=1/Lq1;
	
	fluxs_alpha_dot=U1alpha-R1*I1alpha+k_flux*(I1alpha-Ialpha_est);
	fluxs_beta_dot=U1beta-R1*I1beta+k_flux*(I1beta-Ibeta_est);
	
//	fluxs_alpha+=fluxs_alpha_dot*0.0001f;   //直接积分转速误差比用SOGI大
//	fluxs_beta+=fluxs_beta_dot*0.0001f;
	
	//选择谐振频率是给定值还是估计值
	if(we_sogi_flag==1)
	{
		x_a=fluxs_alpha_dot - SOGI_ualfa_integral_2-SOGI_ualfa_integral_4; //直接用Zalpha效果不好，Ealpha_q有直流偏置
		SOGI_ualfa_integral_2 += omega_e*(x_a*k1_sogi-Ealpha_q)*0.0001f;
		SOGI_ualfa_integral_3 += SOGI_ualfa_integral_2*0.0001f;
		SOGI_ualfa_integral_4 += x_a*kp_sogi*omega_e*0.0001f;
		Ealpha = SOGI_ualfa_integral_2;
		Ealpha_q=SOGI_ualfa_integral_3*omega_e;
		fluxs_alpha=SOGI_ualfa_integral_3;
		
		x_b=fluxs_beta_dot - SOGI_ubeta_integral_2-SOGI_ubeta_integral_4;
		SOGI_ubeta_integral_2 += omega_e*(x_b*k1_sogi-Ebeta_q)*0.0001f;
		SOGI_ubeta_integral_3 += SOGI_ubeta_integral_2*0.0001f;
		SOGI_ualfa_integral_4 += x_b*kp_sogi*omega_e*0.0001f;
		Ebeta = SOGI_ubeta_integral_2;
		Ebeta_q=SOGI_ubeta_integral_3*omega_e;
		fluxs_beta=SOGI_ubeta_integral_3;
		
		ef=-(x_a*Ealpha_q+x_b*Ebeta_q);
		e_nor=2/(Ealpha*Ealpha+Ealpha_q*Ealpha_q+Ebeta*Ebeta+Ebeta_q*Ebeta_q);
		
		temp=ef*gamma1*e_nor*k_fll*omega_e;
		omega_e=omega_e+temp*0.0001f;
	}
	else
	{
		//增加第三条积分支路 系数为k2_sogi
		x_a=fluxs_alpha_dot - SOGI_ualfa_integral_2-SOGI_ualfa_integral_4; //直接用Zalpha效果不好，Ealpha_q有直流偏置
		SOGI_ualfa_integral_2 += we_set*(x_a*k1_sogi-Ealpha_q)*0.0001f;
		SOGI_ualfa_integral_3 += SOGI_ualfa_integral_2*0.0001f;
		SOGI_ualfa_integral_4 += x_a*kp_sogi*we_set*0.0001f;
		Ealpha = SOGI_ualfa_integral_2;
		Ealpha_q=SOGI_ualfa_integral_3*we_set;
		fluxs_alpha=SOGI_ualfa_integral_3;
		
		x_b=fluxs_beta_dot - SOGI_ubeta_integral_2-SOGI_ubeta_integral_4;
		SOGI_ubeta_integral_2 += we_set*(x_b*k1_sogi-Ebeta_q)*0.0001f;
		SOGI_ubeta_integral_3 += SOGI_ubeta_integral_2*0.0001f;
		SOGI_ualfa_integral_4 += x_b*kp_sogi*we_set*0.0001f;
		Ebeta = SOGI_ubeta_integral_2;
		Ebeta_q=SOGI_ubeta_integral_3*we_set;
		fluxs_beta=SOGI_ubeta_integral_3;
	}

	fluxa_alpha=fluxs_alpha-Lq1*I1alpha;
	fluxa_beta=fluxs_beta-Lq1*I1beta;
	
	flux_d=fluxs_alpha*est.costhe+fluxs_beta*est.sinthe;
	flux_q=-fluxs_alpha*est.sinthe+fluxs_beta*est.costhe;
	
	Id_est=(flux_d-Psi_f)*Ld1_reci;
	Iq_est=flux_q*Lq1_reci;
	
	Ialpha_est=Id_est*est.costhe-Iq_est*est.sinthe;
	Ibeta_est=Id_est*est.sinthe+Iq_est*est.costhe;

	if(E_amp<1)
	{
	E_amp=1;
	}
	
	E_amp=_sqrtf(fluxa_alpha*fluxa_alpha+fluxa_beta*fluxa_beta);
	mid_Eamp=1/E_amp;
	Ealpha_nor=-fluxa_alpha*mid_Eamp;     //归一化
	Ebeta_nor=-fluxa_beta*mid_Eamp;
	
	struPI_PLL.Output=PI_Regulator(Ealpha_nor*est.sinthe,Ebeta_nor*est.costhe,&struPI_PLL);
	
	est.the=est.the+tk*struPI_PLL.Output;  //积分器
	if(est.the>6.2831853)
	{
		est.the=est.the-6.2831853;
	}
	else if(est.the<0)
	{
		est.the=est.the+6.2831853;
	}
	if(flag==0)
	{
	 est.the=0;
	}
	est.sinthe=arm_sin_f32(est.the);
	est.costhe=arm_cos_f32(est.the);
	est.we=struPI_PLL.Output;
		
	return est;
}


