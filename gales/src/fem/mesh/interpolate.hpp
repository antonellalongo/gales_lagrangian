#ifndef INTERP_HPP
#define INTERP_HPP

#include "element.hpp"
#include "quad.hpp"


bool interpolate(const element<2>& el, const double x, const double y, const std::vector<double> dofs, const int dof, double& out_u)
   {
       // Baricentric coordinates in a triangle
       if (el.nb_nodes() == 3) 
       {
          double x0 = el.get_x(0);
          double x1 = el.get_x(1);
          double x2 = el.get_x(2);
          double y0 = el.get_y(0);
          double y1 = el.get_y(1);
          double y2 = el.get_y(2);
       
          double lambda0 = ((x1-x)*(y2-y) - (x2-x)*(y1-y))/((x1-x0)*(y2-y0) - (x2-x0)*(y1-y0));
          double lambda1 = ((x2-x)*(y0-y) - (x0-x)*(y2-y))/((x2-x1)*(y0-y1) - (x0-x1)*(y2-y1));
          double lambda2 = 1.0 - lambda0 - lambda1; 
       
          double lambda0t = std::max(0.0, lambda0);
          double lambda1t = std::max(0.0, lambda1);
          double lambda2t = std::max(0.0, lambda2);
          double s = lambda0t + lambda1t +  lambda2t;
          double lambda0h = lambda0t/s;
          double lambda1h = lambda1t/s;
          double lambda2h = lambda2t/s;
           
          int dof0 = el.el_node_vec(0)->first_dof_gid() + dof;
          int dof1 = el.el_node_vec(1)->first_dof_gid() + dof;
          int dof2 = el.el_node_vec(2)->first_dof_gid() + dof;
       
          double u0 = dofs[dof0];
          double u1 = dofs[dof1];
          double u2 = dofs[dof2];
       
          out_u = u0*lambda0h + u1*lambda1h + u2*lambda2h;
          return true;    
       }

       if (el.nb_nodes() == 4)
       {
          const int max_iter = 300000;
          double xi, eta = 0.0;
          std::vector<double> u(4);
          double tol(std::numeric_limits<double>::epsilon()*1e4); 
          for (int i=0; i<4; i++)
                u[i] = dofs[el.el_node_vec(i)->first_dof_gid() + dof];
          
          for (int it=0; it<max_iter; it++)
          {
             point<2> pt(xi, eta);
             quad q(el, pt);            
             
             // Residual F = (x - xq, y - yq)
             const double Fx = q.x() - x;
             const double Fy = q.y() - y;
          
             // Convergence test in physical space
             if (std::sqrt(Fx*Fx + Fy*Fy) < tol) 
             {
                // Interpolate u
                double uq = 0.0;
                for (int a = 0; a < 4; a++) uq += q.sh(a) * u[a];
                out_u = uq;
                return true;
             }
          
             double dxi  = -(q.dxi_dx()*Fx + q.dxi_dy()*Fy);
             double deta = -(q.deta_dx()*Fx + q.deta_dy()*Fy);

             // Optional damping to improve robustness if far from solution
             // Clamp overly large steps (helps for warped quads)
             const double step_norm = std::sqrt(dxi*dxi + deta*deta);
             if (step_norm > 1.0) 
             {
               const double s = 1.0 / step_norm;
               dxi  *= s;
               deta *= s;
             }

             xi  += dxi;
             eta += deta;
          }
          return false;
       }    
       return false;
   }


bool interpolate(const element<2>& el, const double x, const double y, const std::vector<double> u, double& out_u)
   {   
       // Baricentric coordinates in a triangle
       if (el.nb_nodes() == 3) 
       {
          double x0 = el.get_x(0);
          double x1 = el.get_x(1);
          double x2 = el.get_x(2);
          double y0 = el.get_y(0);
          double y1 = el.get_y(1);
          double y2 = el.get_y(2);
       
          double lambda0 = ((x1-x)*(y2-y) - (x2-x)*(y1-y))/((x1-x0)*(y2-y0) - (x2-x0)*(y1-y0));
          double lambda1 = ((x2-x)*(y0-y) - (x0-x)*(y2-y))/((x2-x1)*(y0-y1) - (x0-x1)*(y2-y1));
          double lambda2 = 1.0 - lambda0 - lambda1; 
       
          double lambda0t = std::max(0.0, lambda0);
          double lambda1t = std::max(0.0, lambda1);
          double lambda2t = std::max(0.0, lambda2);
          double s = lambda0t + lambda1t +  lambda2t;
          double lambda0h = lambda0t/s;
          double lambda1h = lambda1t/s;
          double lambda2h = lambda2t/s;
           
          double u0 = u[0];
          double u1 = u[1];
          double u2 = u[2];
       
          out_u = u0*lambda0h + u1*lambda1h + u2*lambda2h;
          return true;    
       }   
     
       if (el.nb_nodes() == 4)
       {
          const int max_iter = 3000000;
          double xi, eta = 0.0;
          double tol(std::numeric_limits<double>::epsilon()*1e4); 
          
          for (int it=0; it<max_iter; it++)
          {
             point<2> pt(xi, eta);
             quad q(el, pt);

             // Residual F = (x - xq, y - yq)
             const double Fx = q.x() - x;
             const double Fy = q.y() - y;
          
             // Convergence test in physical space
             if (std::sqrt(Fx*Fx + Fy*Fy) < tol) 
             {
                // Interpolate u
                double uq = 0.0;
                for (int a = 0; a < 4; a++) uq += q.sh(a) * u[a];
                out_u = uq;
                return true;
             }
          
             double dxi  = -(q.dxi_dx()*Fx + q.dxi_dy()*Fy);
             double deta = -(q.deta_dx()*Fx + q.deta_dy()*Fy);

             // Optional damping to improve robustness if far from solution
             // Clamp overly large steps (helps for warped quads)
             const double step_norm = std::sqrt(dxi*dxi + deta*deta);
             if (step_norm > 1.0) 
             {
               const double s = 1.0 / step_norm;
               dxi  *= s;
               deta *= s;
             }

             xi  += dxi;
             eta += deta;
          }
          return false;
       }   
       return false;        
   }


    bool point_in_triangle_baricentric(const point<2>& p, const point<2>& a, const point<2>& b, const point<2>& c, const double eps = 1e-12)
    {
       // Vectors
       const double v0x = c.get_x() - a.get_x(), v0y = c.get_y() - a.get_y();
       const double v1x = b.get_x() - a.get_x(), v1y = b.get_y() - a.get_y();
       const double v2x = p.get_x() - a.get_x(), v2y = p.get_y() - a.get_y();

       // Compute dot products
       const double d00 = v0x*v0x + v0y*v0y;
       const double d01 = v0x*v1x + v0y*v1y;
       const double d11 = v1x*v1x + v1y*v1y;
       const double d20 = v2x*v0x + v2y*v0y;
       const double d21 = v2x*v1x + v2y*v1y;

       // Compute barycentric coordinates
       const double denom = d00 * d11 - d01 * d01;
       if (std::abs(denom) < eps) return false; // Degenerate triangle

       const double v = (d11 * d20 - d01 * d21) / denom;
       const double w = (d00 * d21 - d01 * d20) / denom;
       const double u = 1.0 - v - w;

       // Inside (including edges) with tolerance
       return (u >= -eps && v >= -eps && w >= -eps); 
    }   


    bool point_in_element(const element<2>& el, const point<2>& p, double eps = 1e-14)
    {
        if (el.nb_nodes() == 3)
        {        
           return(point_in_triangle_baricentric(p, el.el_node_vec(0)->coord(), el.el_node_vec(1)->coord(), el.el_node_vec(2)->coord()));
        }
        
        if (el.nb_nodes() == 4)
        {
          // Triangle 1: (V1, V2, V3)
          if (point_in_triangle_baricentric(p, el.el_node_vec(0)->coord(), el.el_node_vec(1)->coord(), el.el_node_vec(2)->coord()))
             return true;

         // Triangle 2: (V1, V3, V4)
         if (point_in_triangle_baricentric(p, el.el_node_vec(0)->coord(), el.el_node_vec(2)->coord(), el.el_node_vec(3)->coord()))
           return true;

         return false;
      }
      return false;
   }
       



#endif
