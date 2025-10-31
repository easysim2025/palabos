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

#ifndef WALL_LAW_MODELS_HELPERS_H
#define WALL_LAW_MODELS_HELPERS_H

#include <iomanip>
#include <cmath>
#include "gaussLegendreIntegration.h"

namespace plb {
    
namespace fdBoundaryAlgorithm {
    
template<typename T>
inline T sign(T val) {
    if (val > T()) {
        return (T)1;
    } else if (val < T()) {
        return -(T)1;
    }

    return T();
}

template<typename T, template<typename U> class Descriptor>
void fromCellToCellBar(const Cell<T,Descriptor> &cell, Cell<T,Descriptor> &cellBar) {
    T rhoBar;
    Array<T,Descriptor<T>::d> j;
    momentTemplates<T,Descriptor>::get_rhoBar_j(cell, rhoBar, j);
    T jSqr = VectorTemplate<T,Descriptor>::normSqr(j);
    T omegaBar = cell.getDynamics().getOmega();
    T omega = omegaBar/((T)2-omegaBar);
    for (plint iPop = 0; iPop < Descriptor<T>::q; ++iPop) {
        T feq = cell.getDynamics().computeEquilibrium(iPop,rhoBar,j,jSqr);
        T fneqBar = (cell[iPop]-feq)*((T)1-omega/(T)2);
        cellBar[iPop] = feq+fneqBar;
    }
}

template<typename T, template<typename U> class Descriptor>
void fromCellBarToCell(const Cell<T,Descriptor> &cellBar, Cell<T,Descriptor> &cell) {
    T rhoBar;
    Array<T,Descriptor<T>::d> j;
    momentTemplates<T,Descriptor>::get_rhoBar_j(cellBar, rhoBar, j);
    T jSqr = VectorTemplate<T,Descriptor>::normSqr(j);
    T omegaBar = cell.getDynamics().getOmega();
    T omega = omegaBar/((T)2-omegaBar);
    for (plint iPop = 0; iPop < Descriptor<T>::q; ++iPop) {
        T feq = cellBar.getDynamics().computeEquilibrium(iPop,rhoBar,j,jSqr);
        T fneq = (cellBar[iPop]-feq)/((T)1-omega/(T)2);
        cell[iPop] = feq+fneq;
    }
}

template<typename T>
T firstFrictionGuess(T uPrime, T nu, T dp_dx = T(), T A = (T)8.3, T B = (T)1/(T)7) {
    T tau0 = T();
    if (uPrime <= nu/(T)2*std::pow(A,(T)2/((T)1-B))) {
        tau0 = (T)2*nu*uPrime;
    } else {
        tau0 = std::pow(((T)1-B)/(T)2*std::pow(A,((T)1+B)/((T)1-B))*std::pow(nu,(T)1+B)+
                    ((T)1+B)/A*std::pow(nu,B)*uPrime,(T)2/((T)1+B));
    }
    
    return tau0-dp_dx;
}

template<typename T>
T taylorDevelopmentFrictionGuess(T uPrime, T distance, T nu, T dp_dx) {
    
    return -0.5*distance*dp_dx+uPrime*nu/distance;
}
    
template<typename T> 
class NewtonRaphson {
public:
    NewtonRaphson(T epsilon_ = std::numeric_limits<T>::epsilon()*(T)100, plint maxIter_ = 1000) 
    : epsilon(epsilon_), maxIter(maxIter_)
    {  }
    
    virtual ~NewtonRaphson() { }
    
    virtual T f(T xn) = 0;  // f(x)=0 is the implicit function we want to solve to x
    virtual T df(T xn) = 0; // returns df/dx
    
    bool apply(T initialGuess, T &xn) {
        T error = (T)1;
        xn = initialGuess;
        T fun = T();
        T dfun = T();
        for (plint iA = 0; iA < maxIter; ++iA) {
            fun = f(xn);
            dfun = df(xn);
//             pcout << iA << ", " << xn << ", " << fun << ", " << dfun << std::endl;
            if (error < epsilon) {
//                 pcout << iA << ", " << xn << ", " << fun << ", " << dfun << std::endl;
//                 pcout << iA << std::endl;
                return true;
            }
            T xnGuess = xn - fun / dfun;
            error = std::fabs(xn-xnGuess);
            xn = xnGuess;
            if (isnan(xn)) exit(-1);
        }
        
//         std::cout << "last tauW = " << xn << ", absolute error = " << error << ", relative error = " << error/xn << std::endl;
        return false;
    }
    
private:
    T epsilon;
    plint maxIter;
};

template<typename T> 
class Bisection {
public:
    Bisection(T epsilon_ = std::numeric_limits<T>::epsilon()*(T)100, plint maxIter_ = 1000) 
    : epsilon(epsilon_), maxIter(maxIter_)
    {  }
    
    virtual ~Bisection() { }
    
    virtual T f(T xn) = 0;  // f(x)=0 is the implicit function we want to solve to x
    
    bool apply(T x0, T x1, T &xn) {
        PLB_ASSERT(sign(x0) != sign(x1));
        if (x0 > x1) std::swap(x0,x1);
        
        T f0 = f(x0);
        T f1 = f(x1);
        while (sign(f0) == sign(f1)) {
            x0 *= (T)2;
            x1 *= (T)2;
            
            f0 = f(x0);
            f1 = f(x1);
        }
        
        for (plint iA = 0; iA < maxIter; ++iA) {
            xn = (x0+x1)*0.5;
            T fHalf = f(xn);
            
            if (std::fabs(fHalf) < epsilon || (std::fabs(x1-x0)*0.5 < epsilon)) {
                return true;
            }
            
            if (sign(fHalf) == sign(f0)) {
                x0 = xn;
                f0 = f(x0);
            } else {
                x1 = xn;
                f1 = f(x1);
            }
        }
        
//         std::cout << "last tauW = " << xn << ", absolute error = " << std::fabs(f(xn)) << ", relative error = " << f(xn)/xn << std::endl;
        return false;
    }
private:
    int sgn(T val) {
        return (T() < val) - (val < T());
    }
    
private:
    T epsilon;
    plint maxIter;
};

template<typename T> 
class MuskerProfile : public NewtonRaphson<T>{
public:
    MuskerProfile(T uLES_, T y_, T nu_, T kappa_)
        : NewtonRaphson<T>(), uLES(uLES_), y(y_), nu(nu_)
    {  }
    
    virtual T f(T xn)  {
        T uTau = std::sqrt(std::fabs(xn));
        T yplus  = y * uTau/nu;
        T yplus2 = yplus*yplus;
        
        return uLES/uTau-(5.424*std::atan(0.119760479041916168*yplus-0.488023952095808383)+0.434*std::log(std::pow(yplus+(T)10.6,(T)9.6)/util::sqr(yplus2-8.15*yplus+86.0))-3.50727901936264842);
    }
    
    
    virtual T df(T xn) {
        T uTau = std::sqrt(std::fabs(xn));
        T yplus = y * uTau/nu;
        T uTau2 = uTau*uTau;
        T yplus2 = yplus*yplus;
        
        T termOne = std::pow(yplus+(T)10.6,(T)9.6);
        T termThree = (yplus2-8.15*yplus+86);
        T termTwo = util::sqr(termThree);
        termThree *= termTwo;
        
        T duplus_yplus =
            0.649580838323353295/(1.0+util::sqr(0.119760479041916168*yplus-0.488023952095808383))
            +(0.434*(9.6*std::pow(yplus+(T)10.6,(T)8.6)/termTwo-2.0*termOne*(2*yplus-8.15)/termThree))*termTwo/termOne;
        
        T dyplus_duTau = y / nu;
        
        T du_dutau = (-uLES/uTau2-duplus_yplus * dyplus_duTau) * sign(xn) * (T)0.5 / uTau ;
        
        return du_dutau;
    } // returns df/dx
    
private:
    T uLES, y, nu;
};


template<typename T>
class MonkewitzProfile : public NewtonRaphson<T>{
public:
    MonkewitzProfile(T uLES_, T y_, T nu_)
        : NewtonRaphson<T>(), uLES(uLES_), y(y_), nu(nu_)
    {  }

    virtual T f(T xn)  {
        T uTau = std::sqrt(std::fabs(xn));
        T yplus = y * uTau/nu;

        T yplus2 = yplus*yplus;

        T uplus = 0.68285472*std::log(yplus2 + 4.7673096*yplus+9545.9963)+1.2408249*std::atan(0.010238083*yplus+0.024404056)
            +1.2384572*std::log(yplus+95.232690)-0.50435126*std::log(yplus2-7.8796955*yplus+78.389178)
            +4.7413546*std::atan(0.12612158*yplus - 0.49689982)-2.77687771*std::log(yplus2+16.209175*yplus + 933.16587)
            +0.37625729*std::atan(0.033952353*yplus + 0.27516982)+6.5624567*std::log(yplus+13.670520) -5.81785345;

//         pcout << uLES << " " << yplus << " " << uLES/uTau << " " << uplus << std::endl;


        return uLES/uTau-uplus;
    }


    virtual T df(T xn) {
        T uTau = std::sqrt(std::fabs(xn));
        T yplus = y * uTau/nu;

        T uTau2 = uTau*uTau;
        T yplus2 = yplus*yplus;

        T duplus_yplus = ((.68285472*(2*yplus+4.7673096))/(yplus2+4.7673096*yplus+9545.9963)
            +0.1270366831e-1/(1+util::sqr(0.10238083e-1*yplus+0.24404056e-1))+1.2384572/(yplus+95.232690)
            -(.50435126*(2*yplus-7.8796955))/(yplus2-7.8796955*yplus+78.389178)
            +.5979871335/(1+util::sqr(.12612158*yplus-.49689982))
            -(2.77687771*(2*yplus+16.209175))/(yplus2+16.209175*yplus+933.16587)
            +0.1277482033e-1/(1+util::sqr(0.33952353e-1*yplus+.27516982))+6.5624567/(yplus+13.670520));

        T dyplus_duTau = y / nu;

        T du_dutau = (-uLES/uTau2-duplus_yplus * dyplus_duTau) * sign(xn) * (T)0.5 / uTau ;

        return du_dutau;
    } // returns df/dx

private:
    T uLES, y, nu;
};

template<typename T>
class DiffVelDiffY {
public:
    DiffVelDiffY(T dp_dx_, T nu_, T tauW_, T kappa_, T A_) :
        dp_dx(dp_dx_), nu(nu_), tauW(tauW_), kappa(kappa_), A(A_)
    { }
    
    T operator()(T y) {
        T F = (dp_dx*y + tauW);
        T s1 = sign(F);
        T Ml = kappa*y*((T)1-std::exp(-y*std::sqrt(std::fabs(tauW))/(nu*A)));
        
        return (T)2*F/(nu+std::sqrt(nu*nu+(T)4*s1*Ml*Ml*F));
    }
private:
    T dp_dx, nu, tauW, kappa, A;
};

template<typename T>
class DiffDiffVelDiffYDiffTauW {
public:
    DiffDiffVelDiffYDiffTauW(T dp_dx_, T nu_, T tauW_, T kappa_, T A_) :
        dp_dx(dp_dx_), nu(nu_), tauW(tauW_), kappa(kappa_), A(A_)
    { }
    
    T operator()(T y) {
        T F = (dp_dx*y + tauW);
        T s1 = sign(F);
        T s2 = sign(tauW);
        T uTau = std::sqrt(s2*tauW);
        T Ml = kappa*y*((T)1-std::exp(-y*uTau/(nu*A)));
        T delta = nu*nu+4*s1*Ml*Ml*F;

        T dMl_dTauW = (T)0.5*kappa*y*y*s2*std::exp(-y*uTau/(nu*A))/(uTau*nu*A);
        T dF_dTauW  = (T)1;
        
        return (T)2*dF_dTauW/(nu+std::sqrt(delta))-F*((T)8*s1*Ml*F*dMl_dTauW+(T)4*s1*Ml*Ml*dF_dTauW)/(util::sqr(nu+std::sqrt(delta))*std::sqrt(delta));
    }
private:
    T dp_dx, nu, tauW, kappa, A;
};

template<typename T>
class OneDimensionalEquation : public NewtonRaphson<T>{
public:
    OneDimensionalEquation(T uLES_, T dp_dx_, T y_, T nu_, plint N_, T kappa_, T A_)
        : NewtonRaphson<T>(), uLES(uLES_), dp_dx(dp_dx_), y(y_), nu(nu_), N(N_), kappa(kappa_), A(A_)
    { }
    

    virtual T f(T xn)  {
        integration::GaussIntegration<T, DiffVelDiffY<T> > fun(T(), y, N, DiffVelDiffY<T>(dp_dx,nu,xn,kappa,A));

        return fun.integrate() - uLES;
    } // Return f


    virtual T df(T xn) {
        integration::GaussIntegration<T,DiffDiffVelDiffYDiffTauW<T> > fun(T(), y, N, DiffDiffVelDiffYDiffTauW<T>(dp_dx,nu,xn,kappa,A));

        return fun.integrate();
    } // returns df/dx

private:
    T uLES, dp_dx, y, nu;
    plint N;
    T kappa, A;
};

template<typename T>
class OneDimensionalEquationBisection : public Bisection<T>{
public:
    OneDimensionalEquationBisection(T uLES_, T dp_dx_, T y_, T nu_, plint N_, T kappa_, T A_)
        : Bisection<T>(), uLES(uLES_), dp_dx(dp_dx_), y(y_), nu(nu_), N(N_), kappa(kappa_), A(A_)
    { }
    
    
    virtual T f(T xn)  {
        integration::GaussIntegration<T, DiffVelDiffY<T> > fun(T(), y, N, DiffVelDiffY<T>(dp_dx,nu,xn,kappa,A));
        
        return fun.integrate() - uLES;
    } // Return f
    
private:
    T uLES, dp_dx, y, nu;
    plint N;
    T kappa, A;
};

}

template<typename T, template <typename U> class Descriptor>
class WallLawModel {
public : 
    WallLawModel(T uPrime_, T nu_, T threshold_=(T)1) : uPrime(uPrime_), nu(nu_), threshold(threshold_)
    { }
    
    virtual ~WallLawModel()
    { }

    // compute the friction velocity uTau=std::sqrt(tauW)
    T computeFrictionVelocity(T tauW) const {
        return std::sqrt(std::fabs(tauW));
    }

    // compute the friction velocity uTau=std::sqrt(tauW),bysolving iteratively a wall law
    virtual T computeFriction(T distance) const = 0;
    virtual T computeFriction(T distance, T tau0) const = 0;
    virtual T computeVelocity(T distance, T tauW) const      = 0;
    virtual T computeVelocityDeriv(T distance, T tauW) const = 0;
    virtual T computeRANSviscosity(T distance, T tauW) const = 0;
    virtual T computeRANSviscosity(T distance, T tauW, T du_dy) const = 0;
    virtual T computeRANSviscosity(T distance, T tauW, T rho, const Array<T,SymmetricTensor<T,Descriptor>::n> &pi) const = 0;
    virtual T computeRANSviscosity(T distance, T tauW, const Array<T,SymmetricTensor<T,Descriptor>::n> &S) const = 0;
public :
    T getUprime() const { return uPrime; }
    T getNu() const { return nu; }
    T getThreshold() const { return threshold; }
private:
    T uPrime, nu, threshold;
};

template<typename T, template <typename U> class Descriptor>
class MuskerLaw : public WallLawModel<T,Descriptor>
{
public :
    MuskerLaw(T uPrime_, T nu_) : 
        WallLawModel<T,Descriptor>(uPrime_, nu_), kappa((T)0.384), A((T)26)
    {  }
    
    virtual T computeFriction(T distance) const {
        fdBoundaryAlgorithm::MuskerProfile<T> findUtau(this->getUprime(), distance, this->getNu(), kappa);

        T tau0 = fdBoundaryAlgorithm::firstFrictionGuess(this->getUprime(), this->getNu());
        T tauW = T();
        bool found = findUtau.apply(tau0, tauW);
        PLB_ASSERT(found);

        return tauW;
    }
    
    virtual T computeFriction(T distance, T tau0) const {
        fdBoundaryAlgorithm::MuskerProfile<T> findUtau(this->getUprime(), distance, this->getNu(), kappa);
        
        T tauW = T();
        bool found = findUtau.apply(tau0, tauW);
        PLB_ASSERT(found);

        return tauW;
    }
    
    virtual T computeVelocity(T distance, T tauW) const {
        T uTau = std::sqrt(std::fabs(tauW));
        
        T yplus = distance * uTau/this->getNu();
        T yplus2 = yplus*yplus;
        
        T uW = uTau*(5.424*std::atan(0.119760479041916168*yplus-0.488023952095808383)+0.434*std::log(std::pow(yplus+(T)10.6,(T)9.6)/util::sqr(yplus2-8.15*yplus+86.0))-3.50727901936264842);

        return uW;
    }
    
    virtual T computeVelocityDeriv(T distance, T tauW) const {
        T uTau = std::sqrt(std::fabs(tauW));
        T yplus = distance * uTau/this->getNu();
        T yplus2 = yplus*yplus;
        
        T termOne = std::pow(yplus+(T)10.6,(T)9.6);
        T termThree = (yplus2-8.15*yplus+86);
        T termTwo = util::sqr(termThree);
        termThree *= termTwo;
         
        T du_dy = uTau*uTau/this->getNu() *(
            0.649580838323353295/(1.0+util::sqr(0.119760479041916168*yplus-0.488023952095808383))
            +(0.434*(9.6*std::pow(yplus+(T)10.6,(T)8.6)/termTwo-2.0*termOne*(2*yplus-8.15)/termThree))*termTwo/termOne);
        
        return du_dy;
    }
    
    virtual T computeRANSviscosity(T distance, T tauW) const {
        T uTau = std::sqrt(std::fabs(tauW));
        T yPlus = distance * ( uTau / this->getNu());
        T nuVD = util::sqr(kappa*distance*((T)1-std::exp(- yPlus / A) ))*std::fabs(computeVelocityDeriv(distance, tauW));
        T nuTot = this->getNu() + nuVD;
        return nuTot;
        
//         T du_dy0 = computeVelocityDeriv(T(),tauW);
//         T du_dy  = computeVelocityDeriv(distance,tauW);
//         
//         T nuT = this->getNu() * (du_dy0 / du_dy - (T)1);
//         
//         T nuTot = this->getNu() + nuT;
//         return nuTot;
    };

    virtual T computeRANSviscosity(T distance, T tauW, T du_dy) const {
        T uTau = std::sqrt(std::fabs(tauW));
        T yPlus = distance * ( uTau / this->getNu());
        T nuVD = util::sqr(kappa*distance*((T)1-std::exp(- yPlus / A) ))*std::fabs(du_dy);
        T nuTot = this->getNu() + nuVD;
        return nuTot;
        
//         T du_dy0 = computeVelocityDeriv(T(),tauW);
//         
//         T nuT = this->getNu() * (du_dy0 / du_dy - (T)1);
//         
//         T nuTot = this->getNu() + nuT;
//         return nuTot;
    };
    
    virtual T computeRANSviscosity(T distance, T tauW, T rho, const Array<T,SymmetricTensor<T,Descriptor>::n> &pi) const {
        T uTau = std::sqrt(std::fabs(tauW));
        T yPlus = distance * ( uTau / this->getNu());
        T ransConst = kappa*distance*((T)1-std::exp(- yPlus / A) );
        T normPiNeq = std::sqrt((T)2*SymmetricTensor<T,Descriptor>::tensorNormSqr(pi));
        normPiNeq *= (T)2*rho*util::sqr(Descriptor<T>::cs2*ransConst*ransConst);

        T tau = (0.5+this->getNu()*Descriptor<T>::invCs2);
        T nuVD = T();
        if (normPiNeq != T()) { // test to avoid division per 0
            Array<T,SymmetricTensor<T,Descriptor>::n> S =
            (-rho*tau*Descriptor<T>::cs2+std::sqrt(util::sqr(rho*tau*Descriptor<T>::cs2)+normPiNeq)) / normPiNeq * pi;
            
            T sNorm = std::sqrt((T)2*SymmetricTensor<T,Descriptor>::tensorNormSqr(S));
            
            nuVD = ransConst*ransConst*sNorm;
        }
        
        T nuTot = this->getNu() + nuVD;
        return nuTot;
    }
    
    virtual T computeRANSviscosity(T distance, T tauW, const Array<T,SymmetricTensor<T,Descriptor>::n> &S) const {
        T uTau = std::sqrt(std::fabs(tauW));
        T yPlus = distance * ( uTau / this->getNu());
        T ransConst = kappa*distance*((T)1-std::exp(- yPlus / A) );
        T normS = std::sqrt((T)2*SymmetricTensor<T,Descriptor>::tensorNormSqr(S));
        T nuVD = ransConst*ransConst*normS;
        
        T nuTot = this->getNu() + nuVD;
        return nuTot;
    }
private :
    T kappa, A;
};

template<typename T, template <typename U> class Descriptor>
class MonkewitzLaw : public WallLawModel<T,Descriptor>
{
public :
    MonkewitzLaw(T uPrime_, T nu_) : WallLawModel<T,Descriptor>(uPrime_, nu_), kappa((T)0.384), A((T)26), b0((T)0.01/kappa),
            b1((T)1.1e-2), b2((T)1.1e-4), c1(-(T)1e-2), c2((T)6e-3), c3((T)9.977e-4), c4((T)2.2e-5), c5((T)1.0e-6)
    { }

    virtual T computeFriction(T distance) const {
        fdBoundaryAlgorithm::MonkewitzProfile<T> findUtau(this->getUprime(), distance, this->getNu());

        T tau0 = fdBoundaryAlgorithm::firstFrictionGuess(this->getUprime(), this->getNu());
//         T tau0 = util::sqr(0.004287);
        T tauW = T();
        bool found = findUtau.apply(tau0, tauW);
        PLB_ASSERT(found);

        return tauW;
    }
    
    virtual T computeFriction(T distance, T tau0) const {
        fdBoundaryAlgorithm::MonkewitzProfile<T> findUtau(this->getUprime(), distance, this->getNu());
        
        T tauW = T();
        bool found = findUtau.apply(tau0, tauW);
        PLB_ASSERT(found);

        return tauW;
    }

    virtual T computeVelocity(T distance, T tauW) const {
        T uTau = std::sqrt(std::fabs(tauW));

        T yplus = distance * uTau/this->getNu();
        T yplus2 = yplus * yplus;

        T uW = uTau * (0.68285472*std::log(yplus2 + 4.7673096*yplus+9545.9963)
            +1.2408249*std::atan(0.010238083*yplus+0.024404056)+1.2384572*std::log(yplus+95.232690)
            -0.50435126*std::log(yplus2-7.8796955*yplus+78.389178)
            +4.7413546*std::atan(0.12612158*yplus - 0.49689982)
            -2.77687771*std::log(yplus2+16.209175*yplus + 933.16587)+0.37625729*std::atan(0.033952353*yplus + 0.27516982)
            +6.5624567*std::log(yplus+13.670520) -5.81785345);

        return uW;
    }

    virtual T computeVelocityDeriv(T distance, T tauW) const {
        T uTau = std::sqrt(std::fabs(tauW));
        T yplus = distance * uTau/this->getNu();
        T yplus2 = yplus*yplus;
        T yplus3 = yplus2*yplus;
        T yplus4 = yplus3*yplus;
        T yplus5 = yplus4*yplus;


        T du_dy = uTau*uTau/this->getNu() *
            ( b0*(1+b1*yplus+b2*yplus2) / (1+b1*yplus+b2*yplus2+b0*b2*yplus3)
                +(1-b0)*(1+c1*yplus+c2*yplus2) / (1+c1*yplus+c2*yplus2+c3*yplus3+c4*yplus4+c5*yplus5) );

        return du_dy;
    }

    virtual T computeRANSviscosity(T distance, T tauW) const {
        T uTau = std::sqrt(std::fabs(tauW));
        T yPlus = distance * ( uTau / this->getNu());
        T nuVD = util::sqr(kappa*distance*((T)1-std::exp(- yPlus / A) ))*std::fabs(computeVelocityDeriv(distance, tauW));
        T nuTot = this->getNu() + nuVD;
        return nuTot;

//         T du_dy0 = computeVelocityDeriv(T(),tauW);
//         T du_dy  = computeVelocityDeriv(distance,tauW);
//         
//         T nuT = this->getNu() * (du_dy0 / du_dy - (T)1);
// 
//         T nuTot = this->getNu() + nuT;
//         return nuTot;
    };

    virtual T computeRANSviscosity(T distance, T tauW, T du_dy) const {
        T uTau = std::sqrt(std::fabs(tauW));
        T yPlus = distance * ( uTau / this->getNu());
        T nuVD = util::sqr(kappa*distance*((T)1-std::exp(- yPlus / A) ))*std::fabs(du_dy);
        T nuTot = this->getNu() + nuVD;
        return nuTot;
        
//         T du_dy0 = computeVelocityDeriv(T(),tauW);
//         
//         T nuT = this->getNu() * (du_dy0 / du_dy - (T)1);
//         
//         T nuTot = this->getNu() + nuT;
//         return nuTot;
    };
    
    virtual T computeRANSviscosity(T distance, T tauW, T rho, const Array<T,SymmetricTensor<T,Descriptor>::n> &pi) const {
        T uTau = std::sqrt(std::fabs(tauW));
        T yPlus = distance * ( uTau / this->getNu());
        T ransConst = kappa*distance*((T)1-std::exp(- yPlus / A) );
        T normPiNeq = std::sqrt((T)2*SymmetricTensor<T,Descriptor>::tensorNormSqr(pi));
        normPiNeq *= (T)2*rho*util::sqr(Descriptor<T>::cs2*ransConst*ransConst);
        
        T tau = (0.5+this->getNu()*Descriptor<T>::invCs2);
        T nuVD = T();
        if (normPiNeq != T()) { // test to avoid division per 0
            Array<T,SymmetricTensor<T,Descriptor>::n> S =
            (-rho*tau*Descriptor<T>::cs2+std::sqrt(util::sqr(rho*tau*Descriptor<T>::cs2)+normPiNeq)) / normPiNeq * pi;
            
            T sNorm = std::sqrt((T)2*SymmetricTensor<T,Descriptor>::tensorNormSqr(S));
            
            nuVD = ransConst*ransConst*sNorm;
        }
        
        T nuTot = this->getNu() + nuVD;
        return nuTot;
    }
    
    virtual T computeRANSviscosity(T distance, T tauW, const Array<T,SymmetricTensor<T,Descriptor>::n> &S) const {
        T uTau = std::sqrt(std::fabs(tauW));
        T yPlus = distance * ( uTau / this->getNu());
        T ransConst = kappa*distance*((T)1-std::exp(- yPlus / A) );
        T normS = std::sqrt((T)2*SymmetricTensor<T,Descriptor>::tensorNormSqr(S));
        T nuVD = ransConst*ransConst*normS;
        
        T nuTot = this->getNu() + nuVD;
        return nuTot;
    }
private :
    T kappa, A, b0, b1, b2, c0, c1, c2, c3, c4, c5;
};

template<typename T, template <typename U> class Descriptor>
class OneDimEquation : public WallLawModel<T,Descriptor>
{
public :
    OneDimEquation(T uPrime_, T nu_, T dp_dx_, plint N_=10) :
        WallLawModel<T,Descriptor>(uPrime_, nu_), dp_dx(dp_dx_), N(N_), kappa((T)0.384), A((T)26)
    { }

    virtual T computeFriction(T distance) const {
//         T tau0 = fdBoundaryAlgorithm::firstFrictionGuess(this->getUprime(), this->getNu(), dp_dx);
        T tau0 = fdBoundaryAlgorithm::taylorDevelopmentFrictionGuess(this->getUprime(), distance, this->getNu(), dp_dx);
        bool found = false;
        T tauW = T();
        for (plint iFact = 1; iFact*N <= 10000; iFact *= 2) {
            fdBoundaryAlgorithm::OneDimensionalEquation<T> findUtauNewton(this->getUprime(),dp_dx,distance,this->getNu(),N*iFact,kappa,A);
            found = findUtauNewton.apply(tau0, tauW);
            
            if (found) break;
            
            if (std::fabs(tauW) < (T)1) {
                fdBoundaryAlgorithm::OneDimensionalEquationBisection<T> findUtauBisection(this->getUprime(),dp_dx,distance,this->getNu(),N*iFact,kappa,A);
                found = findUtauBisection.apply(-tau0, tau0, tauW);
//                 std::cout << std::setprecision(20) << "dp_dx = " << dp_dx << " , distance = " << distance << " , uPrime = " << this->getUprime() << " , tauW = " << tauW << std::endl;
            }
            
            if (found) break;
        }
        
        PLB_ASSERT(found);

        return tauW;
    }
    
    virtual T computeFriction(T distance, T tau0) const {
        bool found = false;
        T tauW = T();
        for (plint iFact = 1; iFact*N <= 10000; iFact *= 2) {
            fdBoundaryAlgorithm::OneDimensionalEquation<T> findUtau(this->getUprime(),dp_dx,distance,this->getNu(),N*iFact,kappa,A);
            found = findUtau.apply((tau0+fdBoundaryAlgorithm::firstFrictionGuess(this->getUprime(), this->getNu(), dp_dx))/(T)2, tauW);
            if (found) break;
            
            if (!found) {
                std::cout << std::setprecision(25) << "SHIT DIDN'T FIND UTAU FOR IFACT = " << iFact << " !" << std::endl;
                std::cout << std::setprecision(25) << "tau0 = " << tau0 << " , tauw = " << tauW << " , dp_dx = " << dp_dx;
                std::cout << " , uPrime = " << this->getUprime() << " , N = " << N << " , nu = " << this->getNu() << " , distance = " << distance << std::endl;
                std::cout << std::setprecision(25) << "kappa = " << kappa << " , A = " << A << " , found = " << found << std::endl;
            }
        }

        if (!found) {
            std::cout << std::setprecision(25) << "SHIT DIDN'T FIND UTAU!" << std::endl;
            std::cout << std::setprecision(25) << "tau0 = " << tau0 << " , tauw = " << tauW << " , dp_dx = " << dp_dx;
            std::cout << " , uPrime = " << this->getUprime() << " , N = " << N << " , nu = " << this->getNu() << " , distance = " << distance << std::endl;
            std::cout << std::setprecision(25) << "kappa = " << kappa << " , A = " << A << " , found = " << found << std::endl;
        }
        PLB_ASSERT(found);

        return tauW;
    }

    virtual T computeVelocity(T distance, T tauW) const {
        using namespace fdBoundaryAlgorithm;
        integration::GaussIntegration<T, DiffVelDiffY<T> > fun(T(), distance, N, DiffVelDiffY<T>(dp_dx,this->getNu(),tauW,kappa,A));

        return fun.integrate();
    }

    virtual T computeVelocityDeriv(T distance, T tauW) const {

        T F = (dp_dx*distance + tauW);
        T s1 = fdBoundaryAlgorithm::sign(F);
        T uTau = std::sqrt(std::fabs(tauW));
        T Ml = kappa*distance*((T)1-std::exp(-distance*uTau/(this->getNu()*A)));

        return (T)2*F/(this->getNu()+std::sqrt(this->getNu()*this->getNu()+(T)4*s1*Ml*Ml*F));
    }

    virtual T computeRANSviscosity(T distance, T tauW) const {
        T uTau = std::sqrt(std::fabs(tauW));
        T yPlus = distance * ( uTau / this->getNu());
        T nuVD = util::sqr(kappa*distance*((T)1-std::exp(- yPlus / A) ))*std::fabs(computeVelocityDeriv(distance, tauW));
        T nuTot = this->getNu() + nuVD;
        return nuTot;
    };

    virtual T computeRANSviscosity(T distance, T tauW, T du_dy) const {
        T uTau = std::sqrt(std::fabs(tauW));
        T yPlus = distance * ( uTau / this->getNu());
        T nuVD = util::sqr(kappa*distance*((T)1-std::exp(- yPlus / A) ))*std::fabs(du_dy);
        T nuTot = this->getNu() + nuVD;
        return nuTot;
    };
    
    virtual T computeRANSviscosity(T distance, T tauW, T rho, const Array<T,SymmetricTensor<T,Descriptor>::n> &pi) const {
        T uTau = std::sqrt(std::fabs(tauW));
        T yPlus = distance * ( uTau / this->getNu());
        T ransConst = kappa*distance*((T)1-std::exp(- yPlus / A) );
        T normPiNeq = std::sqrt((T)2*SymmetricTensor<T,Descriptor>::tensorNormSqr(pi));
        normPiNeq *= (T)2*rho*util::sqr(Descriptor<T>::cs2*ransConst*ransConst);
        
        T tau = (0.5+this->getNu()*Descriptor<T>::invCs2);
        T nuVD = T();
        if (normPiNeq != T()) { // test to avoid division per 0
            Array<T,SymmetricTensor<T,Descriptor>::n> S =
            (-rho*tau*Descriptor<T>::cs2+std::sqrt(util::sqr(rho*tau*Descriptor<T>::cs2)+normPiNeq)) / normPiNeq * pi;
            
            T sNorm = std::sqrt((T)2*SymmetricTensor<T,Descriptor>::tensorNormSqr(S));
            
            nuVD = ransConst*ransConst*sNorm;
        }
        
        T nuTot = this->getNu() + nuVD;
        return nuTot;
    }
    
    virtual T computeRANSviscosity(T distance, T tauW, const Array<T,SymmetricTensor<T,Descriptor>::n> &S) const {
        T uTau = std::sqrt(std::fabs(tauW));
        T yPlus = distance * ( uTau / this->getNu());
        T ransConst = kappa*distance*((T)1-std::exp(- yPlus / A) );
        T normS = std::sqrt((T)2*SymmetricTensor<T,Descriptor>::tensorNormSqr(S));
        T nuVD = ransConst*ransConst*normS;
        
        T nuTot = this->getNu() + nuVD;
        return nuTot;
    }
private :
    T dp_dx;
    plint N;
    T kappa, A;
};

template<typename T, template<typename U> class Descriptor, class Function, int cz>
class VelocityExp {
public:
    VelocityExp(T nu_, T tauW_, Function f_) :
        tauW(tauW_), f(f_), cs2OverNu(Descriptor<T>::cs2/nu_)
    { }

    T operator()(T y) {
        return std::exp(cs2OverNu * y * cs2OverNu * (T)cz) * f.computeVelocity(y,tauW);
    }
private:
    T tauW;
    Function f;
    T cs2OverNu;
};

template<typename T, template<typename U> class Descriptor, class Function, int cz>
class VelocitySqrExp {
public:
    VelocitySqrExp(T nu_, T tauW_, Function f_) :
        tauW(tauW_), f(f_), cs2OverNu(Descriptor<T>::cs2/nu_)
    { }
    
    T operator()(T y) {
        return std::exp(cs2OverNu * y * cs2OverNu * (T)cz) * util::sqr(f.computeVelocity(y,tauW));
    }
private:
    T tauW;
    Function f;
    T cs2OverNu;
};

template<typename T, template<typename U> class Descriptor, class Function, int cz>
class StressExp {
public:
    StressExp(T nu_, T tauW_, Function f_) :
        nu(nu_), tauW(tauW_), f(f_), cs2OverNu(Descriptor<T>::cs2/nu_)
    { }
    
    T operator()(T y) {
        return std::exp(cs2OverNu * y * cs2OverNu * (T)cz) * (f.computeRANSviscosity(y, tauW)-nu) * f.computeVelocityDeriv(y,tauW);
    }
private:
    T nu, tauW;
    Function f;
    T cs2OverNu;
};

template<typename T, template<typename U> class Descriptor, class Function, int direction>
class OneDimBoltzmannEquation
{
public :
    OneDimBoltzmannEquation(T nu_, Function f_, plint N_=100) :
        nu(nu_), f(f_), N(N_)
    { }

    void completePopulations(Cell<T,Descriptor> &cell, const Cell<T,Descriptor> &cellZero, T rho, T distance, T distanceTwo) {
        typedef Descriptor<T> D;
        typedef long double U;

        fdBoundaryAlgorithm::fromCellBarToCell(cell,cell); // from physical f to lattice fbar
        
        T tauW = f.computeFriction(distanceTwo);

        T ux    = f.computeVelocity(distance, tauW);
        T dn_ux = f.computeVelocityDeriv(distance, tauW);
        T nuT   = f.computeRANSviscosity(distance, tauW)-nu;

        pcout << distance << " " << distanceTwo << " " << rho << " " << nu << std::endl;
        pcout << tauW << " " << ux << " " << dn_ux << " " << nuT << std::endl;

        U cs2OverNu = (U)D::cs2/(U)nu;

        U exp2_m = std::exp(-cs2OverNu*(U)distanceTwo);
        U exp2_p = std::exp( cs2OverNu*(U)distanceTwo);

        U exp_m = std::exp( cs2OverNu*(U)distance);
        U exp_p = std::exp(-cs2OverNu*(U)distance);

        U rhoContribMinusOne = -exp2_m+exp_p;
        U rhoContribPlusOne  = -exp2_p+exp_m;

        pcout << " " << (U)std::exp((U)100.0) << " " << (U)std::exp((U)500.0) << " " << (U)std::exp((U)750.0) << " " << (U)std::exp((U)1000.0) << std::endl;;

        pcout << cs2OverNu << " " << cs2OverNu*distance << " " << cs2OverNu*distanceTwo << " " << exp_m << " " << exp_p << " " << exp2_m << " " << exp2_p << std::endl;

        integration::GaussIntegration<T, VelocityExp<T,Descriptor,Function,-1> > 
            ux_m(distance, distanceTwo, N, VelocityExp<T,Descriptor,Function,-1>(nu,tauW,f));
        integration::GaussIntegration<T, VelocityExp<T,Descriptor,Function,+1> > 
            ux_p(distance, distanceTwo, N, VelocityExp<T,Descriptor,Function,+1>(nu,tauW,f));
        T intUxExpMinusOne = -ux_m.integrate(); // negative sign because intergration limits are swapped
        T intUxExpPlusOne  = -ux_p.integrate(); // negative sign because intergration limits are swapped

        integration::GaussIntegration<T, VelocitySqrExp<T,Descriptor,Function,-1> > 
            uxSqr_m(distance, distanceTwo, N, VelocitySqrExp<T,Descriptor,Function,-1>(nu,tauW,f));
        integration::GaussIntegration<T, VelocitySqrExp<T,Descriptor,Function,+1> > 
            uxSqr_p(distance, distanceTwo, N, VelocitySqrExp<T,Descriptor,Function,+1>(nu,tauW,f));
        
        T intUxSqrExpMinusOne = -uxSqr_m.integrate(); // negative sign because intergration limits are swapped
        T intUxSqrExpPlusOne  = -uxSqr_p.integrate(); // negative sign because intergration limits are swapped

        integration::GaussIntegration<T, StressExp<T,Descriptor,Function,-1> > 
            stress_m(distance, distanceTwo, N, StressExp<T,Descriptor,Function,-1>(nu,tauW,f));
        integration::GaussIntegration<T, StressExp<T,Descriptor,Function,+1> > 
            stress_p(distance, distanceTwo, N, StressExp<T,Descriptor,Function,+1>(nu,tauW,f));
        
        T intDiffVelNuTurbExpMinusOne = -stress_m.integrate(); // negative sign because intergration limits are swapped
        T intDiffVelNuTurbExpPlusOne  = -stress_p.integrate(); // negative sign because intergration limits are swapped

        pcout << rhoContribMinusOne << " " << rhoContribPlusOne << " " << intUxExpMinusOne << " " << intUxExpPlusOne << " ";
        pcout << intUxSqrExpMinusOne << " " << intUxSqrExpPlusOne << " " << intDiffVelNuTurbExpMinusOne << " " << intDiffVelNuTurbExpPlusOne << std::endl;
        
        for (plint iPop = 0; iPop < Descriptor<T>::q; ++iPop) {
            if (D::c[iPop][direction] == 0) {
                T c_u = (T)D::c[iPop][0]*ux;
                T g = (T)1+D::invCs2 * c_u + (T)0.5*util::sqr(D::invCs2)*(util::sqr((T)D::c[iPop][0])-D::cs2)*ux*ux;
                g -= nuT*util::sqr(D::invCs2)*(T)D::c[iPop][0]*(T)D::c[iPop][direction]*dn_ux;
                g *= Descriptor<T>::t[iPop]*rho*Descriptor<T>::cs2/nu;
                
                cell[iPop] = nu * Descriptor<T>::invCs2 * g;
            } else {
                if (D::c[iPop][direction] == -1) {
                    T funZero = cellZero[iPop] * exp2_m;
                    
                    T f = -D::t[iPop] * rho * D::cs2/nu * ( // - sign because of the division by c[i][direction]
                        rhoContribMinusOne + D::c[iPop][0]*D::invCs2*intUxExpMinusOne
                        + (T)0.5*(util::sqr((T)D::c[iPop][0])-D::cs2))*util::sqr(D::invCs2)*intUxSqrExpMinusOne
                        - util::sqr(D::invCs2)*intDiffVelNuTurbExpMinusOne;

                    cell[iPop] = (f + funZero) * exp_m;
                } else {
                    T funZero = cellZero[iPop] * exp2_p;

                    T f = +D::t[iPop] * rho * D::cs2/nu * (// + sign because of the division by c[i][direction]
                        rhoContribPlusOne + D::c[iPop][0]*D::invCs2*intUxExpPlusOne
                        + (T)0.5*(util::sqr((T)D::c[iPop][0])-D::cs2))*util::sqr(D::invCs2)*intUxSqrExpPlusOne
                        - util::sqr(D::invCs2)*intDiffVelNuTurbExpPlusOne;

                    cell[iPop] = (f + funZero) * exp_p;
                }
            }
        }

        fdBoundaryAlgorithm::fromCellToCellBar(cell,cell); // from physical f to lattice fbar
    }
private :
    T nu;
    Function f;
    plint N;
};

}  // namespace plb

#endif  // FINITE_DIFFERENCE_BOUNDARY_PROCESSOR_3D_H
