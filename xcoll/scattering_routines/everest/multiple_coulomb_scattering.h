// copyright ############################### #
// This file is part of the Xcoll package.   #
// Copyright (c) CERN, 2024.                 #
// ######################################### #

#ifndef XCOLL_EVEREST_MULTIPLE_COULOMB_SCATTERING_H
#define XCOLL_EVEREST_MULTIPLE_COULOMB_SCATTERING_H

#ifdef XO_CONTEXT_CPU
#include <math.h>
#include <stdint.h>  // for int64_t etc
#endif /* XO_CONTEXT_CPU */

#include "xobjects/headers/common.h"
#include "xtrack/random/random_src/uniform.h"
// #include "xtrack/random/random_src/uniform_accurate.h"
#include "xcoll/scattering_routines/everest/everest.h"
#include "xcoll/scattering_routines/everest/properties.h"
#include "xcoll/interaction_record/interaction_record_src/interaction_record.h"


GPUFUN
double iterat(double a, double b, double dh, double s) {
    double ds = s;
    while (1) {
        ds = ds*0.5;
        if (s*s*s < (a+b*s)*(a+b*s)) {
            s = s+ds;
        } else {
            s = s-ds;
        }
        if (ds < dh) {
            break;
        } else {
            continue;
        }
    }
    return s;
}


GPUFUN
double soln3(double a, double b, double dh, double smax) {
    double s;
    if (b == 0) {
        s = pow(a,0.6666666666666667);
        if (s > smax) {
            s = smax;
        }
        return s;
    }
    if (a == 0) {
        if (b > 0) {
            s = b*b;
        } else {
            s = 0;
        }
        if (s > smax) {
            s = smax;
        }
        return s;
    }
    if (b > 0) {
        if (smax*smax*smax <= (a + b*smax)*(a + b*smax)) {
            s = smax;
            return s;
        } else {
            s = smax*0.5;
            s = iterat(a,b,dh,s);
        }
    } else {
        double c = (-1*a)/b;
        if (smax < c) {
            if ((smax*smax*smax) <= (a + b*smax)*(a + b*smax)) {
                s = smax;
                return s;
            } else {
                s = smax*0.5;
                s = iterat(a,b,dh,s);
            }
        } else {
            s = c*0.5;
            s = iterat(a,b,dh,s);
        }
    }
    return s;
}


GPUFUN
void scamcs(LocalParticle* part, double x0, double xp0, double s,
            double* out_x, double* out_xp) {
    // Generate two Gaussian random numbers z1 and z2
    double r2 = 0;
    double v1 = 0;
    double v2 = 0;
    while (1) {
        v1 = 2*RandomUniform_generate(part) - 1; // TODO: do we need 64bit randoms?
        v2 = 2*RandomUniform_generate(part) - 1; // TODO: do we need 64bit randoms?
        r2 = v1*v1 + v2*v2;
        if(r2 < 1) {
            break;
        }
    }
    double a   = sqrt((-2*log(r2))/r2);
    double z1  = v1*a;
    double z2  = v2*a;

    // MCS scaling by length in units of radiation length
    double ss  = sqrt(s) * (1 + 0.038*log(s));

    *out_x  = x0  + s*(xp0 + 0.5*ss*(z2 + z1*0.577350269));
    *out_xp = xp0 + ss*z2;
}


GPUFUN
void mcs(EverestData RESTRICT everest, MaterialData RESTRICT material,
         LocalParticle* part, double length, double pc, int edge_check) {

    double const radl = MaterialData_get__radiation_length(material);
    if (radl <= 0) {
        // Unsupported material for MCS
        Drift_single_particle_4d(part, length);
        return;
    }

    InteractionRecordData record = everest->coll->record;
    RecordIndex record_index     = everest->coll->record_index;
    int8_t sc = everest->coll->record_scatterings;

    // First log particle at start of multiple coulomb scattering
    int64_t i_slot = -1;
    if (sc) i_slot = InteractionRecordData_log(record, record_index, part, XC_MULTIPLE_COULOMB_SCATTERING, everest->shape_id);

    double s;
    double theta = 13.6e-3/pc;
    double h   = 0.001;
    double dh  = 0.0001;
    double bn0 = 0.4330127019;
    double rlen0 = length/radl;
    double rlen  = rlen0;

    double x  = LocalParticle_get_x(part);
    double z  = LocalParticle_get_y(part);
#ifdef XCOLL_USE_EXACT
    double xp = LocalParticle_get_exact_xp(part);  // This is tangent
    double zp = LocalParticle_get_exact_yp(part);  // This is tangent
#else
    double xp = LocalParticle_get_xp(part);
    double zp = LocalParticle_get_yp(part);
#endif

    x  = (x/theta)/radl;
    xp = xp/theta;
    z  = (z/theta)/radl;
    zp = zp/theta;

    if (edge_check) {
        while (1) {
            double ae = bn0 * x;
            double be = bn0 * xp;
            // #######################################
            // ae = np.array(ae, dtype=np.double64)
            // be = np.array(be, dtype=np.double64)
            // dh = np.array(dh, dtype=np.double64)
            // rlen = np.array(rlen, dtype=np.double64)
            // s = np.array(s, dtype=np.double64)
            // #######################################
            s = soln3(ae,be,dh,rlen);
            if (s < h) {
                s = h;
            }
            // TODO: should cap s whenever we are out (the two if cases below), because now the scamcs is applied over an s that might be (slightly) too long
            double res_x, res_xp;
            scamcs(part, x, xp, s, &res_x, &res_xp);
            x  = res_x;
            xp = res_xp;
            if (x < 0) {
                // extrapolation back to where x = 0
                s = rlen0 - rlen + (s - x/xp);
                x = 0.0;
                break;
            }
            if (s + dh >= rlen) {
                s = rlen0;
                break;
            }
            rlen = rlen - s;
        }

    } else {
        double res_x, res_xp;
        scamcs(part, x, xp, rlen0, &res_x, &res_xp);
        x  = res_x;
        xp = res_xp;
        s = rlen0;
    }

    double res_z, res_zp;
    scamcs(part, z, zp, s, &res_z, &res_zp);
    z  = res_z;
    zp = res_zp;

    LocalParticle_set_x(part, x*theta*radl);
    LocalParticle_set_y(part, z*theta*radl);
#ifdef XCOLL_USE_EXACT
    LocalParticle_set_exact_xp_yp(part, xp*theta, zp*theta);
#else
    LocalParticle_set_xp_yp(part, xp*theta, zp*theta);
#endif
    LocalParticle_add_to_s(part, s*radl);

    // Finally log particle at end of multiple coulomb scattering
    if (sc) InteractionRecordData_log_child(record, i_slot, part);
}

#endif /* XCOLL_EVEREST_MULTIPLE_COULOMB_SCATTERING_H */
