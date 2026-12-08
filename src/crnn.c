#include <stdlib.h>
#include <math.h>
#include <string.h>
#include <gsl/gsl_errno.h>
#include <gsl/gsl_odeiv2.h>
#include <gsl/gsl_math.h>

#include <R.h>
#include <Rinternals.h>
#include <Rdefines.h>
#include <stdint.h>

#define Rdata SEXP

/* This is a general mass action law model,                         */
/* with a free number of reactions, where                           */
/* a reaction:                                                      */
/*     n[0] X[0] + n[1] X[1] -> n[2] X[2],                          */
/* has the stoichiometry                                            */
/*     nu = {-n[0]; -n[1]; +n[2]},                                  */
/* and reaction flux:                                               */
/*     flux = exp(log[k] + n[0]*log(X[0]) + n[1]*log(X[1])),        */
/* which is the same as:                                            */
/*     flux = exp(l - nu[0]*log(X[0]) - nu[1]*log(X[1])),           */
/* but expressed in terms of stoichiometry.                         */
/*                                                                  */
/* Many quantities are expressed in logarithmic space, e.g.:        */
/*     l = log(k).                                                  */
/* Specifically, reaction fluxes have to be sums of logarithms.     */
/* For this reason, a reversible reaction has to be split up        */
/* into two reactions:                                              */
/*     log(kf*A*B) = log(kf) + log(A) + log(B), whereas             */
/* log(kf*A*B-kr*C) does not split up so neatly.                    */
/* The stoichiometry nu is a matrix in column major order, i.e.     */
/* nu[a,b] = nu[a+A*b], where a and are offsets 0,...,A-1;          */
/* a enumerates the state variables. and b the reactions.           */
/*                                                                  */
/* The stoichiometry of reverse reations nu_b = -nu is implied.     */
/* We re-use nu for backward reaction fluxes, without copying it.   */
/*                                                                  */
/* Reactions can involve a modifier: a reactant that                */
/* isn't consumed by the reaction (enzymes). These                  */
/* wouldn't normally appear in the stoichiometry                    */
/* because their number is conserved. But, they do affect           */
/* the reaction flux.                                               */
/*  For these reasons, there is a second matrix of modifiers:       */
/*     m[i+numStV*j] = {0,1,2,...};                                 */
/* The values of m are only used in flux calculations.              */
/*                                                                  */

struct par {
	double *l;        // log(k), rate coefficients
	double *nu;       // stoichiometry
	double *mu;       // modifiers (enzymes); not consumed or produced
	int numStV;       // number of state variables
	int numPar;       // number of parameters
	int numRct;       // number of reactions
	int dim_l[3];     // dimensions of l
	int dim_nu[3];    // dimensions of nu
	int dim_mu[3];    // dimensions of m
};

// Computes forward and backward mass-action fluxes for reaction `j` (0-based).
// No allocation; reads `p->l`, `p->nu`, `p->mu`, and state `y`.
static inline void crnn_reaction_flux(
	int j,              // which reaction
	const double *y,    // state-variables
	const struct par *p,// parameter struct
	double *fwd_flux,   // out: forward reaction rate, scalar
	double *bwd_flux    // out: reverse reaction rate, scalar
) {
	const int numStV = p->numStV;
	double log_fwd = p->l[l];            // log(kf)
	double log_bwd = p->l[p->numRct+l];  // log(kr)
	double *nu = p->nu;
	double *mu = p->mu;
	double log_y_i;
	for (int i = 0; i < numStV; i++) {
		log_y = log(y[i]);
		if (nu[i+numStV*j] < 0.0) {
			log_fwd += fabs(nu[i+numStV*j]) * log_y_i;  // reactant (nu < 0 -> -nu > 0)
		} else if (nu[i+numStV*j] > 0.0) {
			log_bwd += fabs(nu[i+numStV*j]) * log_y_i;  // product
		}
		if (mu[i+numStV*j] > 0.0) {
			log_fwd += fabs(mu[i+numStV*j]) * log_y_i;  // catalytic modifiers
			log_bwd += fabs(mu[i+numStV*j]) * log_y_i;
		}
	}
	*fwd_flux = exp(log_fwd);
	*bwd_flux = exp(log_bwd);
}

int CRNN_vf(double t, double *y, double *f, void *par){
	if (!par) return GSL_EINVAL;
	struct par *p = par;
	const int numRct=p->numRct;
	const int numStV=p->numStV;
	if (!y || !f) return(numStV);
	int i,j;
	double *nu=p->nu;
	double fwdFlux;
	double bwdFlux;
	double netFlux;
	memset(f,0,numStV*sizeof(double));
	for (j = 0; j < numRct; j++) {
		crnn_reaction_flux(j,y,p,&fwdFlux,&bwdFlux);
		netFlux = fwdFlux - bwdFlux;
		for (i = 0; i < numStV; i++) {
			f[i] += nu[i+numStV*j]*netFlux;
		}
	}
	return GSL_SUCCESS;
}

// calculates the Jacobian of the system\
// when the output `*jac` is missing, the function returns the needed matrix size for jac
// when `*par` is missing, GSL_EINVAL is returned
int CRNN_jac(double t, double *y, double *jac, double dfdt[], void *par){
	if (!par) return GSL_EINVAL;
	struct par *p=par;
	const int numRct=p->numRct;
	const int numStV=p->numStV;
	if (!y || !jac) return numStV*numStV;
	int i,j,k;
	double *l=p->l;
	double *nu=p->nu;
	double *m=p->m;
	double fwdFlux;
	double bwdFlux;
	memset(jac,0,(size_t) numStV * numStV * sizeof(double));
	if (dfdt) {
		memset(dfdt,0,numStV*sizeof(double));
	}
	for (k = 0; k < numRct; k++) {
		crnn_reaction_flux(k,y,p,&fwdFlux,&bwdFlux);
		for (i = 0; i < numStV; i++){
			for (j = 0; j < numStV; j++) {
				if (y[j]>0) {
					jac[i*numStV+j] += nu[i+numStV*k]*(fwdFlux*(nu[j+numStV*k]<0) - bwdFlux*(nu[j+numStV*k]>0))*fabs(nu[j+numStV*k])/y[j];
					if (mu[j+numStV*k]>0) {
						jac[i*numStV+j] += nu[i+numStV*k]*(fwdFlux - bwdFlux)*mu[j+numStV*k]/y[j];
					}
				}
			}
		}
	}
	return GSL_SUCCESS;
}

/* These are the default initial conditions for y.   */
/* They may depend on the parameters,                */
/* and time of initialization t.                     */
int CRNN_init(double t, double *y, void *par){
	if(!y || !par) return(numStV);
	struct par *p=par;
	const int numStV=p->numStV;
	memset(y,0,numStV*sizeof(double));
	return GSL_SUCCESS;
}

static int prod(int *v, int n){
	int i;
	int p=1;
	for (i=0;i<n;i++){
		p*=v[i];
	}
	return p;
}

static double sec(clock_t c){
	double t=(double) c;
	return t/CLOCKS_PER_SEC;
}

static int r_dim_to_int(const Rdata x, int dim[static 3]){
	if (TYPEOF(x) != REALSXP && TYPEOF(x) != INTSXP) return EXIT_FAILURE;
	Rdata r_dims = getAttrib(x, R_DimSymbol);
	switch (LENGTH(r_dims)){
	case 3:
		memcpy(dim,INTEGER(r_dims),sizeof(int)*3);
		break;
	case 2:
		memcpy(dim,INTEGER(r_dims),sizeof(int)*2);
		dim[2]=1;
		break;
	default:
		REprintf("[%s] The CRNN parameters should be 2 or 3 dimensional numeric arrays (not %i). ",__func__,LENGTH(r_dims));
		Rf_error("bad parameters passed to solver.");
		return EXIT_FAILURE;
	}
	return EXIT_SUCCESS;
}

// no allocations will be made
// k can be used to select matrices in a 3rd dimension
struct par CRNN_par(Rdata lparameters, Rdata stoichiometry, Rdata modifiers, size_t k){
	struct par p;
	Rdata r_dims_l = getAttrib(lparameters, R_DimSymbol);
	Rdata r_dims_nu = getAttrib(stoichiometry, R_DimSymbol);
	Rdata r_dims_mu = getAttrib(modifiers, R_DimSymbol);
	p.numStV=nrows(stoichiometry);
	p.numRct=ncols(stoichiometry);
	r_dim_to_int(lparameters,p.dim_l);
	r_dim_to_int(stoichiometry,p.dim_nu);
	r_dim_to_int(modifiers,p.dim_mu);
	p.l = REAL(lparameters)+(k%p.dim_l[2])*prod(p.dim_l,2);
	p.nu = REAL(stoichiometry)+(k%p.dim_nu[2])*prod(p.dim_nu,2);
	p.mu = REAL(modifiers)+(k%p.dim_mu[2])*prod(p.dim_mu,2);
	return p;
}

static void update_initial_values(gsl_vector *y0, gsl_odeiv2_system sys, Rdata iv){
	gsl_vector_view r_init;
	if (!y0 || !sys.params) return;
	if (iv != R_NilValue && IS_VECTOR(iv) && TYPEOF(iv) == REALSXP && length(iv) == y0->size){
		r_init = gsl_vector_view_array(REAL(iv),length(iv));
		gsl_vector_memcpy(y0,&(r_init.vector));
	}
}

// simulates a time-series experiment, as an ODE, using the functions
// above: CRNN_vf and CRNN_jac, contained in `sys`
static int simulate_time_series(
	const gsl_odeiv2_system sys,   // the system to integrate
	gsl_odeiv2_driver* driver,     // the GSL driver that is used to integrate `sys`, is mutated
	double t0,                     // the initial time: y(t0) = y0
	const gsl_vector *y0,          // initial value
	const gsl_vector *time,        // a vector of time-points
	const struct event *event,     // a struct array with scheduled events
	gsl_matrix *Yout,              // (OUT) return value, pre-allocated
	double time_limit_seconds,     // time limit for solution
	int *n                         // (OUT) number of steps taken
){
	gsl_set_error_handler_off();
	if (!time || !time->size) return 1;
	int nt=time->size;
	int ny=(int) sys.dimension;
	gsl_vector *y=gsl_vector_alloc(ny);
	gsl_vector_memcpy(y,y0);
	gsl_vector_view Yout_row;
	int i=0,j,nL,nDose;
	double t=t0;
	double tf,te;
	int status=GSL_SUCCESS;
	double dose=0;
	int label=0;
	clock_t ct0=clock();
	double elapsed_sec;
	*n = 0;
	for (j=0, i=0; j<nt; j++){
		tf=gsl_vector_get(time,j);
		while (event && i<event->nt && event->time[i] <= tf) {
			te=event->time[i];
			status=gsl_odeiv2_driver_apply(driver, &t, te, y->data);
			*n += driver->e->count; //gsl_odeiv2_step_n_actual(driver->s); // next we definitely reset
			if (status!=GSL_SUCCESS){
				gsl_vector_free(y);
				gsl_odeiv2_driver_reset(driver);
				return(status);
			}
			switch (event->type){
			case model_func_event:
				nL = event->nL;
				nDose = event->nDose;
				if (event->dose && nDose) dose = event->dose[i % nDose];
				if (event->label && nL) label = event->label[i % nL];
				if (ODE_event) ODE_event(te,y->data,sys.params,label,dose);
				break;
			}
			status=gsl_odeiv2_driver_reset(driver);
			if (status!=GSL_SUCCESS){
				gsl_vector_free(y);
				gsl_odeiv2_driver_reset(driver);
				return(status);
			}
			i++;
		}
		if (tf>t) status=gsl_odeiv2_driver_apply(driver, &t, tf, y->data);
		elapsed_sec = sec(clock()-ct0);
		if (elapsed_sec > time_limit_seconds){
			status = TIME_LIMIT_ERROR;
		}
		if(status==GSL_SUCCESS){
			Yout_row = gsl_matrix_row(Yout,j);
			gsl_vector_memcpy(&(Yout_row.vector),y);
		} else {
			break;
		}
	}
	gsl_vector_free(y);
	*n += driver->e->count; //gsl_odeiv2_step_n_actual(driver->s);
	gsl_odeiv2_driver_reset(driver);
	return status;
}

static void set_names(Rdata list, const char *names[])
{
	ssize_t i=0;
	ssize_t n=0;
	while (names && names[i++]){
		n++;
	}
	if (n==0) return;
	Rdata rnames=PROTECT(allocVector(STRSXP, n));
	for (i=0;i<n;i++){
		SET_STRING_ELT(rnames,i,mkChar(names[i]));
	}
	SET_NAMES(list,rnames);
	UNPROTECT(1);
}

Rdata /* the trajectories as a list (same size as experiments) */
r_gsl_odeiv2_crnn(
 Rdata modelName, /* a string */
 Rdata experiments, /* a list of simulation experiments */
 Rdata lparameters, /* a matrix of parameterization columns, in log-space */
 Rdata stoichiometry, /* a matrix of stoichiometric coefficients */
 Rdata modifiers, /* a matrix of rate modifiers (catalytic enzymes) */
 Rdata absolute_tolerance, /* absolute tolerance for GSL's solver */
 Rdata relative_tolerance, /* relative tolerance for GSL's solver */
 Rdata initial_step_size, /* initial guess for the step size */
 Rdata method, /* integration method (integer) */
 Rdata time_limit_seconds, /* time limit in seconds */
 Rdata nmax) /* nmax for the odeiv2 driver */
{
	gsl_set_error_handler_off();
	if (TYPEOF(lparameters) != REALSXP) Rf_error("lparameters must be numeric (REALSXP).");
	if (TYPEOF(stoichimetry) != REALSXP) Rf_error("stoichiometry must be numeric (REALSXP).");
	if (TYPEOF(modifiers) != REALSXP) Rf_error("modifiers must be numeric (REALSXP).");
	const gsl_odeiv2_step_type* step_types[] = {gsl_odeiv2_step_msbdf, gsl_odeiv2_step_msadams, gsl_odeiv2_step_bsimp, gsl_odeiv2_step_rk4imp, gsl_odeiv2_step_rk2imp, gsl_odeiv2_step_rk1imp, gsl_odeiv2_step_rk8pd, gsl_odeiv2_step_rkck, gsl_odeiv2_step_rkf45, gsl_odeiv2_step_rk4, gsl_odeiv2_step_rk2, NULL};
	int i,j,k,status=GSL_SUCCESS;
	double abs_tol=asReal(absolute_tolerance);
	double rel_tol=asReal(relative_tolerance);
	double h=asReal(initial_step_size);
	R_xlen_t N=GET_LENGTH(experiments);
	int m = asInteger(method);
	if (m<0 || m>10) error("Invalid method.");
	const gsl_odeiv2_step_type * T=step_types[m]; //gsl_odeiv2_step_msbdf;
	struct par p = CRNN_par(lparameters,stoichiometry,modifiers,0) /* l, nu, m */
	size_t M=p.dim_l[2];
	Rdata res_list = PROTECT(NEW_LIST(N)); /* use VECTOR_ELT and SET_VECTOR_ELT */
	SET_NAMES(res_list, GET_NAMES(experiments));
	Rdata yf_list, Y, iv, t, cpuSeconds, numSteps, Status;
	double t0;
	clock_t ct0, ct1;
	const char *yf_names[]={"state","cpuSeconds","numSteps","status",NULL};
	gsl_vector_view time;
	gsl_matrix_view y;
	size_t nt;
	struct event *ev=NULL;
	double *f;
	gsl_odeiv2_system sys;
	sys.function=CRNN_vf;
	sys.jacobian=CRNN_jac;
	sys.dimension=p.numStV;
	sys.params = &p;
	size_t ny = sys.dimension;
	gsl_vector *initial_value=gsl_vector_alloc(ny);
	unsigned long NMAX=asInteger(nmax);
	gsl_odeiv2_driver *driver = gsl_odeiv2_driver_alloc_y_new(&sys,T,h,abs_tol,rel_tol);
	if (NMAX) gsl_odeiv2_driver_set_nmax(driver,NMAX);
	for (i=0; i<N; i++){
		iv = from_list(
			VECTOR_ELT(experiments,i),
			"initial_value initialState initialValue initialValues iv"
		);
		t = PROTECT(AS_NUMERIC(from_list(VECTOR_ELT(experiments,i),"time times t outputTimes")));
		t0 = asReal(
			from_list(
				VECTOR_ELT(experiments,i),
				"initial_time initialTime t0 T0"
			)
		);
		ev = event_from_R(
			from_list(
				VECTOR_ELT(experiments,i),
				"event events scheduledEvents scheduledEvent scheduled_event"
			)
		);
		update_initial_values(initial_value,sys,iv);
		nt = length(t);
		time=gsl_vector_view_array(REAL(t),nt);
		Y=PROTECT(alloc3DArray(REALSXP,ny,nt,M));
		cpuSeconds=PROTECT(NEW_NUMERIC(M));
		numSteps=PROTECT(NEW_INTEGER(M));
		Status=PROTECT(NEW_INTEGER(M));
		for (j=0; j<ny*nt*M; j++) REAL(Y)[j]=NA_REAL; /* initialize to NA */
		for (k=0;k<M;k++){
			p = CRNN_par(lparameters,stoichiometry,modifiers,k);
			y = gsl_matrix_view_array(REAL(Y)+(nt*ny*k),nt,ny);
			ct0=clock();
			status=simulate_time_series(
				sys,
				driver,
				t0,
				initial_value,
				&(time.vector),
				ev,
				&(y.matrix),
				asReal(time_limit_seconds),
				INTEGER(numSteps)+k
			);
			ct1=clock();
			REAL(cpuSeconds)[k] = sec(ct1-ct0);
			INTEGER(Status)[k] = status;
		}
		yf_list=PROTECT(NEW_LIST(4));
		SET_VECTOR_ELT(yf_list,0,Y);
		SET_VECTOR_ELT(yf_list,1,cpuSeconds);
		SET_VECTOR_ELT(yf_list,2,numSteps);
		SET_VECTOR_ELT(yf_list,3,Status);
		set_names(yf_list,yf_names);
		SET_VECTOR_ELT(res_list,i,yf_list);
		if (ev) event_free(&ev);
		UNPROTECT(6);
	} // experiments: 0 to N-1
	UNPROTECT(1); /* res_list */
	gsl_vector_free(initial_value);
	gsl_odeiv2_driver_free(driver);
	return res_list;
}
