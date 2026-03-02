#ifndef _GALES_F_DRAG_LIFT_ISOTHERMAL_HPP_
#define _GALES_F_DRAG_LIFT_ISOTHERMAL_HPP_



#include <numeric>
#include <algorithm>
#include <vector>
#include <map>

#include <boost/numeric/ublas/vector.hpp>
#include <boost/tuple/tuple.hpp>




namespace GALES {


  /**
      This file computed drag and list coefficients for fluid_sc solver  
  */



  template<int dim> class f_drag_lift_isothermal{};


  template<>
  class f_drag_lift_isothermal<2>
  {
    using vec = boost::numeric::ublas::vector<double>;
    point<2> dummy_;   
    
    public:
    
    void execute
    (
      model<2>& f_model,
      fluid_properties& props, 
      double& C_d,
      double& C_l,
      double& C_d_r,
      double& C_l_t
    )
    {        
        const auto& mesh(f_model.mesh());
        vec dofs_fluid;
        
        vec I(3,0.0);
        vec dI_dx(3,0.0), dI_dy(3,0.0);

        double fx(0.0), fy(0.0);
        double sr(0.0), st(0.0);
        
        for(const auto& el : mesh.bd_elements())
        {
          f_model.extract_element_dofs(*el, dofs_fluid);
          
          for(int i=0; i<el->nb_sides(); i++)
          {
            if(el->is_side_on_boundary(i))
            {
              auto side_flag = el->side_flag(i);
              
              if(side_flag==f_model.setup().pp_bd_flag())
              {
                for(const auto& quad_ptr: el->quad_b(i))
                {                  
                  quad_ptr->interpolate(dofs_fluid, I);
                  quad_ptr->x_derivative_interpolate(dofs_fluid, dI_dx);
                  quad_ptr->y_derivative_interpolate(dofs_fluid, dI_dy);

                  const double dv1_1(dI_dx[1]), dv2_1(dI_dx[2]), dv1_2(dI_dy[1]), dv2_2(dI_dy[2]);
                  const double shear_rate =  sqrt(std::pow(dv1_1,2) + std::pow(dv2_2,2) + 2.0*std::pow(dv1_2 + dv2_1,2));
                  const double p = I[0];
                                    
                  props.properties(p, shear_rate);
                  const double mu = props.mu();
                  const double lambda = -2.0/3*mu; 
                   
                  const double sigma11 = lambda*(dv1_1 + dv2_2) + 2*mu*dv1_1 - p;
                  const double sigma22 = lambda*(dv1_1 + dv2_2) + 2*mu*dv2_2 - p;
                  const double sigma12 = mu*(dv1_2 + dv2_1);
                                    
                  const auto JN = quad_ptr->JN();
                  const auto N = quad_ptr->N();
                  const auto J_bd = quad_ptr->J_bd();
                  const auto W_bd = quad_ptr->W_bd();
                  fx += sigma11*JN[0] + sigma12*JN[1];
                  fy += sigma12*JN[0] + sigma22*JN[1];  
                  //std::cerr<<sigma11<<" "<<sigma22<<" "<<sigma12<<std::endl;
                  sr += (sigma11*pow(N[0],2)+sigma22*pow(N[1],2)+2*N[0]*N[1]*sigma12)*J_bd*W_bd;
                  st += (sigma11*pow(N[1],2)+sigma22*pow(N[0],2)-2*N[0]*N[1]*sigma12)*J_bd*W_bd;
                }
              }  
            }                
          }
        }
        
        double Fx, Fy;
        MPI_Reduce(&fx, &Fx, 1, MPI_DOUBLE, MPI_SUM, 0, MPI_COMM_WORLD);
        MPI_Reduce(&fy, &Fy, 1, MPI_DOUBLE, MPI_SUM, 0, MPI_COMM_WORLD);
        
        double St, Sr;
        MPI_Reduce(&sr, &Sr, 1, MPI_DOUBLE, MPI_SUM, 0, MPI_COMM_WORLD);
        MPI_Reduce(&st, &St, 1, MPI_DOUBLE, MPI_SUM, 0, MPI_COMM_WORLD);

        const double rho_inf = f_model.setup().pp_rho_inf();
        const double v_inf = f_model.setup().pp_v_inf();
        const double D = f_model.setup().pp_cylinder_diameter();
                
        C_d = Fx/(0.5*rho_inf*v_inf*v_inf*D);
        C_l = Fy/(0.5*rho_inf*v_inf*v_inf*D);
        
        C_d_r = Sr/(rho_inf*v_inf*v_inf*D);
        C_l_t = St/(rho_inf*v_inf*v_inf*D);
        
    }    


  };
 
 
 
 
  
}

#endif
