/* This file is part of the Palabos library.
 * Copyright (C) 2009, 2010 Jonas Latt
 * E-mail contact: jonas@lbmethod.org
 * The most recent release of Palabos can be downloaded at 
 * <http://www.lbmethod.org/palabos/>
 *
 * The library Palabos is free software: you can redistribute it and/or
 * modify it under the terms of the GNU General Public License as
 * published by the Free Software Foundation, either version 3 of the
 * License, or (at your option) any later version.
 *
 * The library is distributed in the hope that it will be useful,
 * but WITHOUT ANY WARRANTY; without even the implied warranty of
 * MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
 * GNU General Public License for more details.
 *
 * You should have received a copy of the GNU General Public License
 * along with this program.  If not, see <http://www.gnu.org/licenses/>.
*/

#ifndef GAUSS_LEGENGRE_INTEGRATION_H
#define GAUSS_LEGENGRE_INTEGRATION_H

#include <iomanip>
#include <math.h>

namespace plb {
    
    
namespace integration {
/** gauss-legendre integration points and weights in an arbitraty interval for integration order n.
 *  The code is taken from Numerical Recipes in C.
 **/
    
template<typename T> 
class GaussLegendreAbscissasAndWeights {
public:
    GaussLegendreAbscissasAndWeights(T x1_, T x2_, plint n_, T epsilon_ = 1.0e-11) 
        : x1(x1_), x2(x2_), n(n_), epsilon(epsilon_)
    {  
        x.resize(n+1);
        w.resize(n+1);
        
        gauleg(x,w);
    }
    
    std::vector<T> &getX() { return x; }
    std::vector<T> &getW() { return w; }
    
    std::vector<T> const &getX() const { return x; }
    std::vector<T> const &getW() const { return w; }
    
private:
    void gauleg(std::vector<T> &x, std::vector<T> &w)
    // Given the lower and upper limits of integration x1 and x2, and given n, this routine returns
    // arrays x[1..n] and w[1..n] of length n, containing the abscissas and weights of the Gauss-
    // Legendre n-point quadrature formula.
    {
        plint m,j,i;
        T z1,z,xm,xl,pp,p3,p2,p1;
    //     High precision is a good idea for this routine.
        m=(n+1)/2;
    //     The roots are symmetric in the interval, so we only have to find half of them.
        xm=0.5*(x2+x1);
        xl=0.5*(x2-x1);
        for (i=1;i<=m;i++) {
    //         Loop over the desired roots.
            z=std::cos((T)3.14159*(i-0.25)/(n+0.5));
    //         Starting with the above approximation to the ith root, we enter the main loop of
    //         refinement by Newton’s method.
            do {
                p1=1.0;
                p2=0.0;
                for (j=1;j<=n;j++) {
    //                 Loop up the recurrence relation to get the
                    p3=p2;
    //                 Legendre polynomial evaluated at z.
                    p2=p1;
                    p1=((2.0*j-1.0)*z*p2-(j-1.0)*p3)/j;
                }
    //             p1 is now the desired Legendre polynomial. We next compute pp, its derivative,
    //             by a standard relation involving also p2, the polynomial of one lower order.
                pp=n*(z*p1-p2)/(z*z-1.0);
                z1=z;
                z=z1-p1/pp;
    //             Newton’s method.
            } while (std::fabs(z-z1) > epsilon);
            x[i]=xm-xl*z;
    //         Scale the root to the desired interval,
            x[n+1-i]=xm+xl*z;
    //         and put in its symmetric counterpart.
            w[i]=2.0*xl/((1.0-z*z)*pp*pp);
    //         Compute the weight
            w[n+1-i]=w[i];
    //         and its symmetric counterpart.
        }
    };
    
private:
    T x1, x2;
    plint n;
    T epsilon;
    std::vector<T> x, w;
};

template<typename T, class Function> 
class GaussIntegration {
public:
    GaussIntegration(T x1_, T x2_, plint n_, Function f_) 
        : x1(x1_), x2(x2_), n(n_), f(f_)
    {  
        GaussLegendreAbscissasAndWeights<T> xAndW(x1,x2,n);
        
        x = xAndW.getX(); // abscissas are already rescaled for non -1...1 intervals
        w = xAndW.getW(); // abscissas are already rescaled for non -1...1 intervals
    }

    T integrate() {
        T val = T();
        
        for (plint iA = 1; iA < n+1; ++iA) {  // legendre wights and abscissas are stored in 1..n.
            val += w[iA] * f(x[iA]);
        }
        return val;
    }
private:
    T x1, x2;
    plint n;
    Function f;
    std::vector<T> x, w;
};

} // legPoly

}  // namespace plb

#endif  // GAUSS_LEGENGRE_INTEGRATION_H
