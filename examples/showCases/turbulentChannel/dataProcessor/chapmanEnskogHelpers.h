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

#ifndef CHAPMAN_ENSKOG_HELPERS_H
#define CHAPMAN_ENSKOG_HELPERS_H

namespace plb {

template<typename T, template<typename U> class Descriptor>
struct ChapmanEnskog {
    enum {rho=0, jx=1, jy=2, jz=3, xx=4, yy=5, zz=6, xy=7, yz=8, xz=9, zxx=12};
    static const T defaultM[Descriptor<T>::q][Descriptor<T>::q];
    static const T prefact[Descriptor<T>::q];
    static const T defaultInvM[Descriptor<T>::q][Descriptor<T>::q];

    T M[Descriptor<T>::q][Descriptor<T>::q];
    T invM[Descriptor<T>::q][Descriptor<T>::q];

    ChapmanEnskog() {
        for (plint iPop = 0; iPop < Descriptor<T>::q; ++iPop) {
            for (plint jPop = 0; jPop < Descriptor<T>::q; ++jPop) {
                M[iPop][jPop] = defaultM[iPop][jPop];
                invM[iPop][jPop] = defaultInvM[iPop][jPop];
            }
        }
    }

    ChapmanEnskog(T c[Descriptor<T>::q][Descriptor<T>::d]) {
        typedef Descriptor<T> D;
        using namespace util;

        for (plint iPop = 0; iPop < Descriptor<T>::q; ++iPop) {
            M[0][iPop]  = (T)1;          // 1
            M[1][iPop]  = (T)c[iPop][0]; // cx
            M[2][iPop]  = (T)c[iPop][1]; // cy
            M[3][iPop]  = (T)c[iPop][2]; // cz
            M[4][iPop]  = util::sqr((T)c[iPop][0])-D::cs2; // cx^2-cs^2
            M[5][iPop]  = util::sqr((T)c[iPop][1])-D::cs2; // cy^2-cs^2
            M[6][iPop]  = util::sqr((T)c[iPop][2])-D::cs2; // cz^2-cs^2
            M[7][iPop]  = (T)c[iPop][0]*(T)c[iPop][1]; // cx*cy
            M[8][iPop]  = (T)c[iPop][1]*(T)c[iPop][2]; // cx*cy
            M[9][iPop]  = (T)c[iPop][0]*(T)c[iPop][2]; // cx*cy

            M[10][iPop] = (T)c[iPop][0]*M[5][iPop]; // cx*M_5
            M[11][iPop] = (T)c[iPop][1]*M[6][iPop]; // cy*M_6
            M[12][iPop] = (T)c[iPop][2]*M[4][iPop]; // cz*M_4

            M[13][iPop] = (M[4][iPop]+D::cs2-(T)0.5)*(M[5][iPop]-M[6][iPop]); // M_4+cs2-1/2)*(M_5-M_6)
            M[14][iPop] = (M[6][iPop]+D::cs2-(T)0.5)*(M[4][iPop]-M[5][iPop]+M[13][iPop])/(T)2; // M_6+cs2-1/2)*(M_4-M_5+M_13)/2

            M[15][iPop] = (sqr(D::invCs2)*(sqr(sqr(c[iPop][0]))+sqr(sqr(c[iPop][1]))+sqr(sqr(c[iPop][2])))+(T)1-(T)4*D::invCs2*(sqr(c[iPop][0])+sqr(c[iPop][1])+sqr(c[iPop][2]))+(T)2*D::invCs2*(sqr(c[iPop][0]*c[iPop][1])+sqr(c[iPop][1]*c[iPop][2])+sqr(c[iPop][0]*c[iPop][2])));
            
//             M[15][iPop] = sqr(D::invCs2)*(sqr(M[4][iPop]) + sqr(M[5][iPop]) + sqr(M[6][iPop]))-(T)2*M[0][iPop]
//                 -(T)2*D::invCs2*(sqr(c[iPop][0])+sqr(c[iPop][1])+sqr(c[iPop][2])-(sqr(M[7][iPop]) + sqr(M[8][iPop]) + sqr(M[9][iPop])));

            M[16][iPop] = M[15][iPop] * c[iPop][0]-M[10][iPop]*(T)1.5;
            M[17][iPop] = M[15][iPop] * c[iPop][1]-M[11][iPop]*(T)1.5;
            M[18][iPop] = M[15][iPop] * c[iPop][2]-M[12][iPop]*(T)1.5;
            
        }
    }
    
    void decompose(const Array<T,Descriptor<T>::q> &cell, Array<T,Descriptor<T>::q> &decomp) {
        for (plint iPop = 0; iPop < Descriptor<T>::q; ++iPop) {
            decomp[iPop] = T();
            for (plint jPop = 0; jPop < Descriptor<T>::q; ++jPop) {
                decomp[iPop] += M[iPop][jPop] * cell[jPop];
            }
        }
    }
    
    void recompose(Array<T,Descriptor<T>::q> &cell, const Array<T,Descriptor<T>::q> &decomp) {
        for (plint iPop = 0; iPop < Descriptor<T>::q; ++iPop) {
            cell[iPop] = T();
        }
        
        for (plint jPop = 0; jPop < Descriptor<T>::q; ++jPop) {
            for (plint iPop = 0; iPop < Descriptor<T>::q; ++iPop) {
                cell[jPop] += Descriptor<T>::t[jPop]*prefact[iPop]*M[iPop][jPop] * decomp[iPop];
            }
        }
    }

//     void recompose(Array<T,Descriptor<T>::q> &cell, const Array<T,Descriptor<T>::q> &decomp) {
//         for (plint iPop = 0; iPop < Descriptor<T>::q; ++iPop) {
//             cell[iPop] = T();
//             for (plint jPop = 0; jPop < Descriptor<T>::q; ++jPop) {
//                 cell[iPop] += invM[iPop][jPop] * decomp[jPop];
//             }
//         }
//     }

    
    void completePopulations(Cell<T,Descriptor> &cell, T rho, const Array<T,Descriptor<T>::d> &u, T du_dy, T omega) {
        
        typedef Descriptor<T> D;
        T rhoBar = D::rhoBar(rho);
        Dynamics<T,Descriptor>& dynamics = cell.getDynamics();
        
        Array<T,Descriptor<T>::d>  j = rho * u;
        T jSqr = VectorTemplate<T,Descriptor>::normSqr(j);
        
        T a10  = -(T)1/omega * rho * du_dy / (T)3;
//         T a13  = -(T)1/omega * ((T)2/(T)3) * rho * u[0] * du_dy;
        for (plint iPop = 0; iPop < D::q; ++iPop) {
            T v10 = (T)D::c[iPop][0]*(T)D::c[iPop][2];
//             T v13 = (T)D::c[iPop][2]*(util::sqr(D::c[iPop][0])-Descriptor<T>::cs2);
            
//             cell[iPop] = dynamics.computeEquilibrium(iPop,rhoBar,j,jSqr)
//                             + D::t[iPop] * ( 
//                                 +util::sqr(D::invCs2)*v10*a10
//                                 +(T)1/((T)2*util::sqr(D::cs2)*D::cs2)*v13*a13);
                            
            cell[iPop] = dynamics.computeEquilibrium(iPop,rhoBar,j,jSqr)
                        + D::t[iPop] * ( 
                            +util::sqr(D::invCs2)*v10*a10);
        }
    }    
};

template<typename T, template<typename U> class Descriptor>
const T ChapmanEnskog<T,Descriptor>::defaultM[Descriptor<T>::q][Descriptor<T>::q] =
{
    {(T)1, (T)1, (T)1, (T)1, (T)1, (T)1, (T)1, (T)1, (T)1, (T)1, (T)1, (T)1, (T)1, (T)1, (T)1, (T)1, (T)1, (T)1, (T)1},
    {T(), -1, T(), T(), -1, -1, -1, -1, T(), T(), (T)1, T(), T(), (T)1, (T)1, (T)1, (T)1, T(), T()},
    {T(), T(), -1, T(), -1, (T)1, T(), T(), -1, -1, T(), (T)1, T(), (T)1, -1, T(), T(), (T)1, (T)1},
    {T(), T(), T(), -1, T(), T(), -1, (T)1, -1, (T)1, T(), T(), (T)1, T(), T(), (T)1, -1, (T)1, -1},
    {-(T)1/(T)3, (T)2/(T)3, -(T)1/(T)3, -(T)1/(T)3, (T)2/(T)3, (T)2/(T)3, (T)2/(T)3, (T)2/(T)3, -(T)1/(T)3, -(T)1/(T)3, (T)2/(T)3, -(T)1/(T)3, -(T)1/(T)3, (T)2/(T)3, (T)2/(T)3, (T)2/(T)3, (T)2/(T)3, -(T)1/(T)3, -(T)1/(T)3},
    {-(T)1/(T)3, -(T)1/(T)3, (T)2/(T)3, -(T)1/(T)3, (T)2/(T)3, (T)2/(T)3, -(T)1/(T)3, -(T)1/(T)3, (T)2/(T)3, (T)2/(T)3, -(T)1/(T)3, (T)2/(T)3, -(T)1/(T)3, (T)2/(T)3, (T)2/(T)3, -(T)1/(T)3, -(T)1/(T)3, (T)2/(T)3, (T)2/(T)3},
    {-(T)1/(T)3, -(T)1/(T)3, -(T)1/(T)3, (T)2/(T)3, -(T)1/(T)3, -(T)1/(T)3, (T)2/(T)3, (T)2/(T)3, (T)2/(T)3, (T)2/(T)3, -(T)1/(T)3, -(T)1/(T)3, (T)2/(T)3, -(T)1/(T)3, -(T)1/(T)3, (T)2/(T)3, (T)2/(T)3, (T)2/(T)3, (T)2/(T)3},
    {T(), T(), T(), T(), (T)1, -1, T(), T(), T(), T(), T(), T(), T(), (T)1, -1, T(), T(), T(), T()},
    {T(), T(), T(), T(), T(), T(), T(), T(), (T)1, -1, T(), T(), T(), T(), T(), T(), T(), (T)1, -1},
    {T(), T(), T(), T(), T(), T(), (T)1, -1, T(), T(), T(), T(), T(), T(), T(), (T)1, -1, T(), T()},
    {T(), (T)1/(T)3, T(), T(), -(T)2/(T)3, -(T)2/(T)3, (T)1/(T)3, (T)1/(T)3, T(), T(), -(T)1/(T)3, T(), T(), (T)2/(T)3, (T)2/(T)3, -(T)1/(T)3, -(T)1/(T)3, T(), T()},
    {T(), T(), (T)1/(T)3, T(), (T)1/(T)3, -(T)1/(T)3, T(), T(), -(T)2/(T)3, -(T)2/(T)3, T(), -(T)1/(T)3, T(), -(T)1/(T)3, (T)1/(T)3, T(), T(), (T)2/(T)3, (T)2/(T)3},
    {T(), T(), T(), (T)1/(T)3, T(), T(), -(T)2/(T)3, (T)2/(T)3, (T)1/(T)3, -(T)1/(T)3, T(), T(), -(T)1/(T)3, T(), T(), (T)2/(T)3, -(T)2/(T)3, -(T)1/(T)3, (T)1/(T)3},
    {T(), T(), -(T)1/(T)2, (T)1/(T)2, (T)1/(T)2, (T)1/(T)2, -(T)1/(T)2, -(T)1/(T)2, T(), T(), T(), -(T)1/(T)2, (T)1/(T)2, (T)1/(T)2, (T)1/(T)2, -(T)1/(T)2, -(T)1/(T)2, T(), T()},
    {T(), -(T)1/(T)2, (T)1/(T)4, (T)1/(T)4, (T)1/(T)4, (T)1/(T)4, (T)1/(T)4, (T)1/(T)4, -(T)1/(T)2, -(T)1/(T)2, -(T)1/(T)2, (T)1/(T)4, (T)1/(T)4, (T)1/(T)4, (T)1/(T)4, (T)1/(T)4, (T)1/(T)4, -(T)1/(T)2, -(T)1/(T)2},
    {(T)1, -(T)2, -(T)2, -(T)2, (T)1, (T)1, (T)1, (T)1, (T)1, (T)1, -(T)2, -(T)2, -(T)2, (T)1, (T)1, (T)1, (T)1, (T)1, (T)1},
    {T(), (T)3/(T)2, T(), T(), T(), T(), -(T)3/(T)2, -(T)3/(T)2, T(), T(), -(T)3/(T)2, T(), T(), T(), T(), (T)3/(T)2, (T)3/(T)2, T(), T()},
    {T(), T(), (T)3/(T)2, T(), -(T)3/(T)2, (T)3/(T)2, T(), T(), T(), T(), T(), -(T)3/(T)2, T(), (T)3/(T)2, -(T)3/(T)2, T(), T(), T(), T()},
    {T(), T(), T(), (T)3/(T)2, T(), T(), T(), T(), -(T)3/(T)2, (T)3/(T)2, T(), T(), -(T)3/(T)2, T(), T(), T(), T(), (T)3/(T)2, -(T)3/(T)2}
};

template<typename T, template<typename U> class Descriptor>
const T ChapmanEnskog<T,Descriptor>::prefact[Descriptor<T>::q] =
    {(T)1, (T)Descriptor<T>::invCs2, (T)Descriptor<T>::invCs2, (T)Descriptor<T>::invCs2, 
    (T)0.5*util::sqr(Descriptor<T>::invCs2), (T)0.5*util::sqr(Descriptor<T>::invCs2), (T)0.5*util::sqr(Descriptor<T>::invCs2), util::sqr(Descriptor<T>::invCs2), util::sqr(Descriptor<T>::invCs2), util::sqr(Descriptor<T>::invCs2), 
    0.5*util::sqr(Descriptor<T>::invCs2)*Descriptor<T>::invCs2, 0.5*util::sqr(Descriptor<T>::invCs2)*Descriptor<T>::invCs2, 0.5*util::sqr(Descriptor<T>::invCs2)*Descriptor<T>::invCs2,util::sqr(Descriptor<T>::invCs2), (T)4*Descriptor<T>::invCs2,(T)0.5,(T)2,(T)2,(T)2};

template<typename T, template<typename U> class Descriptor>
const T ChapmanEnskog<T,Descriptor>::defaultInvM[Descriptor<T>::q][Descriptor<T>::q] =
{
    {(T)1/(T)3, T(), T(), T(), -(T)1/(T)2, -(T)1/(T)2, -(T)1/(T)2, T(), T(), T(), T(), T(), T(), T(), T(), (T)1/(T)6, T(), T(), T()},
    {(T)1/(T)18, -(T)1/(T)6, T(), T(), (T)1/(T)6, -(T)1/(T)12, -(T)1/(T)12, T(), T(), T(), (T)1/(T)4, T(), T(), T(), -(T)1/(T)3, -(T)1/(T)18, (T)1/(T)6, T(), T()},
    {(T)1/(T)18, T(), -(T)1/(T)6, T(), -(T)1/(T)12, (T)1/(T)6, -(T)1/(T)12, T(), T(), T(), T(), (T)1/(T)4, T(), -(T)1/(T)4, (T)1/(T)6, -(T)1/(T)18, T(), (T)1/(T)6, T()},
    {(T)1/(T)18, T(), T(), -(T)1/(T)6, -(T)1/(T)12, -(T)1/(T)12, (T)1/(T)6, T(), T(), T(), T(), T(), (T)1/(T)4, (T)1/(T)4, (T)1/(T)6, -(T)1/(T)18, T(), T(), (T)1/(T)6},
    {(T)1/(T)36, -(T)1/(T)12, -(T)1/(T)12, T(), (T)1/(T)12, (T)1/(T)12, -(T)1/(T)24, (T)1/(T)4, T(), T(), -(T)1/(T)4, (T)1/(T)8, T(), (T)1/(T)8, (T)1/(T)12, (T)1/(T)72, T(), -(T)1/(T)12, T()},
    {(T)1/(T)36, -(T)1/(T)12, (T)1/(T)12, T(), (T)1/(T)12, (T)1/(T)12, -(T)1/(T)24, -(T)1/(T)4, T(), T(), -(T)1/(T)4, -(T)1/(T)8, T(), (T)1/(T)8, (T)1/(T)12, (T)1/(T)72, T(), (T)1/(T)12, T()},
    {(T)1/(T)36, -(T)1/(T)12, T(), -(T)1/(T)12, (T)1/(T)12, -(T)1/(T)24, (T)1/(T)12, T(), T(), (T)1/(T)4, (T)1/(T)8, T(), -(T)1/(T)4, -(T)1/(T)8, (T)1/(T)12, (T)1/(T)72, -(T)1/(T)12, T(), T()},
    {(T)1/(T)36, -(T)1/(T)12, T(), (T)1/(T)12, (T)1/(T)12, -(T)1/(T)24, (T)1/(T)12, T(), T(), -(T)1/(T)4, (T)1/(T)8, T(), (T)1/(T)4, -(T)1/(T)8, (T)1/(T)12, (T)1/(T)72, -(T)1/(T)12, T(), T()},
    {(T)1/(T)36, T(), -(T)1/(T)12, -(T)1/(T)12, -(T)1/(T)24, (T)1/(T)12, (T)1/(T)12, T(), (T)1/(T)4, T(), T(), -(T)1/(T)4, (T)1/(T)8, T(), -(T)1/(T)6, (T)1/(T)72, T(), T(), -(T)1/(T)12},
    {(T)1/(T)36, T(), -(T)1/(T)12, (T)1/(T)12, -(T)1/(T)24, (T)1/(T)12, (T)1/(T)12, T(), -(T)1/(T)4, T(), T(), -(T)1/(T)4, -(T)1/(T)8, T(), -(T)1/(T)6, (T)1/(T)72, T(), T(), (T)1/(T)12},
    {(T)1/(T)18, (T)1/(T)6, T(), T(), (T)1/(T)6, -(T)1/(T)12, -(T)1/(T)12, T(), T(), T(), -(T)1/(T)4, T(), T(), T(), -(T)1/(T)3, -(T)1/(T)18, -(T)1/(T)6, T(), T()},
    {(T)1/(T)18, T(), (T)1/(T)6, T(), -(T)1/(T)12, (T)1/(T)6, -(T)1/(T)12, T(), T(), T(), T(), -(T)1/(T)4, T(), -(T)1/(T)4, (T)1/(T)6, -(T)1/(T)18, T(), -(T)1/(T)6, T()},
    {(T)1/(T)18, T(), T(), (T)1/(T)6, -(T)1/(T)12, -(T)1/(T)12, (T)1/(T)6, T(), T(), T(), T(), T(), -(T)1/(T)4, (T)1/(T)4, (T)1/(T)6, -(T)1/(T)18, T(), T(), -(T)1/(T)6},
    {(T)1/(T)36, (T)1/(T)12, (T)1/(T)12, T(), (T)1/(T)12, (T)1/(T)12, -(T)1/(T)24, (T)1/(T)4, T(), T(), (T)1/(T)4, -(T)1/(T)8, T(), (T)1/(T)8, (T)1/(T)12, (T)1/(T)72, T(), (T)1/(T)12, T()},
    {(T)1/(T)36, (T)1/(T)12, -(T)1/(T)12, T(), (T)1/(T)12, (T)1/(T)12, -(T)1/(T)24, -(T)1/(T)4, T(), T(), (T)1/(T)4, (T)1/(T)8, T(), (T)1/(T)8, (T)1/(T)12, (T)1/(T)72, T(), -(T)1/(T)12, T()},
    {(T)1/(T)36, (T)1/(T)12, T(), (T)1/(T)12, (T)1/(T)12, -(T)1/(T)24, (T)1/(T)12, T(), T(), (T)1/(T)4, -(T)1/(T)8, T(), (T)1/(T)4, -(T)1/(T)8, (T)1/(T)12, (T)1/(T)72, (T)1/(T)12, T(), T()},
    {(T)1/(T)36, (T)1/(T)12, T(), -(T)1/(T)12, (T)1/(T)12, -(T)1/(T)24, (T)1/(T)12, T(), T(), -(T)1/(T)4, -(T)1/(T)8, T(), -(T)1/(T)4, -(T)1/(T)8, (T)1/(T)12, (T)1/(T)72, (T)1/(T)12, T(), T()},
    {(T)1/(T)36, T(), (T)1/(T)12, (T)1/(T)12, -(T)1/(T)24, (T)1/(T)12, (T)1/(T)12, T(), (T)1/(T)4, T(), T(), (T)1/(T)4, -(T)1/(T)8, T(), -(T)1/(T)6, (T)1/(T)72, T(), T(), (T)1/(T)12},
    {(T)1/(T)36, T(), (T)1/(T)12, -(T)1/(T)12, -(T)1/(T)24, (T)1/(T)12, (T)1/(T)12, T(), -(T)1/(T)4, T(), T(), (T)1/(T)4, (T)1/(T)8, T(), -(T)1/(T)6, (T)1/(T)72, T(), T(), -(T)1/(T)12}
};

}  // namespace plb

#endif  // WALL_LAW_BOUNDARY_PROCESSOR_3D_HH
