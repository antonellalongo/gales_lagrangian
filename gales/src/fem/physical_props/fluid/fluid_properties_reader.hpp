#ifndef GALES_FLUID_PROPERTIES_READER_HPP
#define GALES_FLUID_PROPERTIES_READER_HPP



#include "chemicals.hpp"
#include "mixtures.hpp"



namespace GALES {



   /**
        This class reads fluid properties.
        To distinguish between the type of a material we use keywords: mix_of_mix, mix_of_ch, magma_mix, ch_as_mix, ch
        The lines of the file are read by function "read_one_line" defined in algorithm file.
        Whatever is read from the file is printed in outfile file at runtime to check if everything was defined in the right way.
   */






class fluid_properties_reader
{

  using vec = boost::numeric::ublas::vector<double>;
  
  public:

  template<typename T>
  fluid_properties_reader(T& props)
  {  
      std::vector<std::string> s;
      std::ifstream file("props.txt");
      if(!file.is_open())
      {
         Error("unable to open and read  'props.txt' "); 
      }

      while(file)
      {
         read_one_line(file, s);         
         if(s[0] == "fluid")
         {
            read_f_material(file, s, props);
         }
      }
      file.close();                  
  }





  //-------------------------------------------------------------------------------------------------------------------------------------        
  /// Deleting the copy and move constructors - no duplication/transfer in anyway
  fluid_properties_reader(const fluid_properties_reader&) = delete;               //copy constructor
  fluid_properties_reader& operator=(const fluid_properties_reader&) = delete;    //copy assignment operator
  fluid_properties_reader(fluid_properties_reader&&) = delete;                    //move constructor  
  fluid_properties_reader& operator=(fluid_properties_reader&&) = delete;         //move assignment operator 
  //-------------------------------------------------------------------------------------------------------------------------------------




  /**  
       This function reads fluid material properties.  
  */
  template<typename T>
  void read_f_material(std::ifstream& file, std::vector<std::string>& s, T& props)
  {
     while(file)
     {
         read_one_line(file, s); 

         if(s[0] == "{")
         {
              print_only_pid<0>(std::cerr)<<"\n"<<"---------------------------------- fluid material ---------------------------------------"<<"\n";                      
         } 
         else if(s[0] == "Sutherland_law")
         {
            props.Sutherland_law(true);
            props.Sutherland_law_a(stod(s[1])); 
            props.Sutherland_law_b(stod(s[2])); 
         }   
         else if(s[0] == "isothermal_T" || s[0] == "Isothermal_T" || s[0] == "ISOTHERMAL_T")
         {
            props.isothermal_T(stod(s[1])); 
         }   
         else if(s[0] == "custom_mix")
         {
            read_custom_mix(file, s, props);                                  
         }
         else if(s[0] == "magma_mix")
         {
            read_magma_mix(file, s, props);
         }
         else if(s[0] == "magma_class_Gabriel")
         {
            read_class(file, s, props, s[0]);
         }
         else if(s[0] == "water_steam")
         {
            read_class(file, s, props, s[0]);
         }
         else if(s[0] == "magma_class_laura")
         {
            read_class(file, s, props, s[0]);
         }
         else if(s[0] == "ch")
         {
           read_ch(file, s, props);
         }
         else if(s[0] == "mix")
         {
            read_mix(file, s, props);
         }
         else if(s[0] == "}")
         {
            print_only_pid<0>(std::cerr)<<"----------------------------------------------------------------------------------------"<<"\n";             
            return;
         }
     }    
  }




   
  /**
      This functions reads mixture made of components.
      components can be of any type: ch, magma_mixture, etc.
  */
  template<typename T>
  void read_mix(std::ifstream& file, std::vector<std::string>& s, T& props)
  {           
     while(file)
     {
         read_one_line(file, s);         
                  
         if(s[0] == "{")
         {
            print_only_pid<0>(std::cerr)<<"  mix:  "<<"\n\n";                      
         }
         else if(s[0] == "custom_mix")
         {
            read_custom_mix(file, s, props);                                  
         }
         else if(s[0] == "magma_mix")
         {
            read_magma_mix(file, s, props);
         }
         else if(s[0] == "magma_class_Gabriel")
         {
            read_class(file, s, props, s[0]);
         }
         else if(s[0] == "water_steam")
         {
            read_class(file, s, props, s[0]);
         }
         else if(s[0] == "magma_class_laura")
         {
            read_class(file, s, props, s[0]);
         }
         else if(s[0] == "ch")
         {
           read_ch(file, s, props);
         }
         else if(s[0] == "}")
         {
             props.nb_comp(props.comp_ptrs().size());
             return;
         }    
     }            
  }

















  /**
         This reads a custom mixture as one mixture component.
  */
  template<typename T>
  void read_custom_mix(std::ifstream& file, std::vector<std::string>& s, T& props)
  {       
     double rho(0.0), mu(0.0), cp(0.0), alpha(0.0), beta(0.0), kappa(0.0);
     while(file)
     {
         read_one_line(file, s);          

         if(s[0] == "{")
         {
           print_only_pid<0>(std::cerr)<<"    custom mix:  "<<"\n\n";         
         }
         else if(s[0] == "rho")
         {
           rho = stod(s[1]);
           print_only_pid<0>(std::cerr)<<"            rho: "<<rho<<"\n";
         }               
         else if(s[0] == "mu")
         {
           mu = stod(s[1]);
           print_only_pid<0>(std::cerr)<<"            mu: "<<mu<<"\n";
         }               
         else if(s[0] == "cp")
         {
           cp = stod(s[1]);             
           print_only_pid<0>(std::cerr)<<"            cp: "<<cp<<"\n";
         }  
         else if(s[0] == "kappa")
         {
           kappa = stod(s[1]);   
           print_only_pid<0>(std::cerr)<<"            kappa: "<<kappa<<"\n";
         }  
         else if(s[0] == "alpha")
         {
           alpha = stod(s[1]);             
           print_only_pid<0>(std::cerr)<<"            alpha: "<<alpha<<"\n";
         }  
         else if(s[0] == "beta")
         {
           beta = stod(s[1]);             
           print_only_pid<0>(std::cerr)<<"            beta: "<<beta<<"\n\n";
         }  
         else if(s[0] == "}")
         {    
          /**  
             After reading the custom mixture at "}" we create a shared pointer of "base_component" type 
             with address of the object of custom mixture type and push it to "comp_ptrs_" vector.
             Here we are using run time polymorphism in which a pointer to base class can be assigned to the address of the derived class.
             The virtual function will make sure that call goes to the "magma_mixture" class
          */
          std::shared_ptr<base_component> ptr = std::make_shared<custom_mixture>(rho, mu, cp, kappa, alpha, beta);
          props.comp_ptrs().push_back(ptr);
          return;
         }   
     }               
  }













  /**
       This function reads magma mixture
  */
  template<typename T>
  void read_magma_mix(std::ifstream& file, std::vector<std::string>& s, T& props)
  {
     std::string name;
     std::vector<double> oxide_wf(10,0.0);
     double melt_kappa(1.5);
     double h2o_wf(0.0), co2_wf(0.0);
     double h2o_l_cp(2278.0), h2o_l_kappa(0.64);
     double co2_l_cp(2278.0), co2_l_kappa(0.64);
     double crystal_fraction(0.0), crystal_rho(0.0);
     std::string gas_on_mu_model, crystal_on_mu_model;
     
     while(file)
     {
       read_one_line(file, s);     

       if(s[0] == "{")
       {
          print_only_pid<0>(std::cerr)<<"    magma mix:  "<<"\n\n";                    
       }
       else if(s[0] == "name")
       {         
          name = s[1]; 
          print_only_pid<0>(std::cerr)<<"        name: "<<name<<"\n";
       }   
       else if(s[0] == "oxide_wf")
       {  
         for(int i=0; i<10; i++)  
           oxide_wf[i] = stod(s[1+i]);

         std::stringstream ss;
         for(int i=0; i<10; i++)  ss<< oxide_wf[i]<<"  "; 
         print_only_pid<0>(std::cerr)<<"        oxide_wf: "<<ss.str()<<"\n";
       }    
       else if(s[0] == "melt_kappa")   
       {
          melt_kappa = stod(s[1]);
          print_only_pid<0>(std::cerr)<<"        melt_kappa: "<<melt_kappa<<"\n\n";   
       }                 
       else if(s[0] == "h2o_wf")
       {         
          h2o_wf = stod(s[1]); 
          print_only_pid<0>(std::cerr)<<"        h2o_wf: "<<h2o_wf<<"\n";
       }   
       else if(s[0] == "h2o_l_cp")
       {         
          h2o_l_cp = stod(s[1]); 
          print_only_pid<0>(std::cerr)<<"        h2o_l_cp: "<<h2o_l_cp<<"\n";
       }   
       else if(s[0] == "h2o_l_kappa")
       {         
          h2o_l_kappa = stod(s[1]); 
          print_only_pid<0>(std::cerr)<<"        h2o_l_kappa: "<<h2o_l_kappa<<"\n";
       }   
       else if(s[0] == "co2_wf")
       {         
          co2_wf = stod(s[1]); 
          print_only_pid<0>(std::cerr)<<"        co2_wf: "<<co2_wf<<"\n";
       }   
       else if(s[0] == "co2_l_cp")
       {         
          co2_l_cp = stod(s[1]); 
          print_only_pid<0>(std::cerr)<<"        co2_l_cp: "<<co2_l_cp<<"\n";
       }   
       else if(s[0] == "co2_l_kappa")
       {         
          co2_l_kappa = stod(s[1]); 
          print_only_pid<0>(std::cerr)<<"        co2_l_kappa: "<<co2_l_kappa<<"\n";
       }   
       else if(s[0] == "crystal_fraction")
       {         
          crystal_fraction = stod(s[1]); 
          print_only_pid<0>(std::cerr)<<"        crystal_fraction: "<<crystal_fraction<<"\n";
       }   
       else if(s[0] == "crystal_rho")
       { 
          crystal_rho = stod(s[1]); 
          print_only_pid<0>(std::cerr)<<"        crystal_rho: "<<crystal_rho<<"\n";
       }  
       else if(s[0] == "gas_on_mu_model")
       {       
          gas_on_mu_model = s[1];
          print_only_pid<0>(std::cerr)<<"        gas_on_mu_model: "<< gas_on_mu_model<<"\n";         
       }  
       else if(s[0] == "crystal_on_mu_model")   
       {
          crystal_on_mu_model = s[1];
          print_only_pid<0>(std::cerr)<<"        crystal_on_mu_model: "<<crystal_on_mu_model<<"\n\n";   
       }                 
       else if(s[0] == "}")
       {
          /**  
             After reading the magma mixture at "}" we create a shared pointer of "base_component" type 
             with address of the object of magma mixture type and push it to "comp_ptrs_" vector.
             Here we are using run time polymorphism in which a pointer to base class can be assigned to the address of the derived class.
             The virtual function will make sure that call goes to the "magma_mixture" class
          */
          std::shared_ptr<base_component> ptr = std::make_shared<magma_mixture>(name, oxide_wf, melt_kappa, h2o_wf, h2o_l_cp, h2o_l_kappa, co2_wf, co2_l_cp, 
                                                                         co2_l_kappa, gas_on_mu_model, crystal_on_mu_model, crystal_fraction, crystal_rho);
          props.comp_ptrs().push_back(ptr);
          return;
       }   
     }  
  }













  /**
       This function reads a class for a given class_name; 
       This is used when nothing is read as input and everything is defined in the class       
  */
  template<typename T>
  void read_class(std::ifstream& file, std::vector<std::string>& s, T& props, const std::string class_name)
  {
     std::string name;
     while(file)
     {
       read_one_line(file, s);     

       if(s[0] == "{")
       {
          print_only_pid<0>(std::cerr)<<"    "<<class_name<<":  \n";                    
       }
       else if(s[0] == "name")
       {         
          name = s[1]; 
          print_only_pid<0>(std::cerr)<<"        name: "<<name<<"\n\n";
       }   
       else if(s[0] == "}")
       {
          std::shared_ptr<base_component> ptr = nullptr;
          if(class_name == "magma_class_Gabriel")  ptr = std::make_shared<magma_class_Gabriel>();
          else if(class_name == "water_steam")  ptr = std::make_shared<water_steam>();
          else if(class_name == "magma_class_laura")  ptr = std::make_shared<magma_class_laura>();       
          else Error("There is no defined class with this name");   
                    
          props.comp_ptrs().push_back(ptr);
          return;     
       }   
     }  
  } 







  /**
      This function reads custom ch.  
      After reading from the file a shared pointer of type "base_component" with address of the 
      object of the defined type is pushed to comp_ptrs_ vector of props
      Here run time polymorphism is used.
  */
  template<typename T>
  void read_ch(std::ifstream& file, std::vector<std::string>& s, T& props)
  {       
     std::shared_ptr<base_component> ptr = nullptr;
     while(file)
     {
         read_one_line(file, s); 
         
         if(s[0] == "{")
         {
            // do nothing
         }                          
         else if(s[0] == "ideal_gas" && (s[1] == "air" || s[1] == "Air" || s[1] == "AIR"))                         /// ideal_gas    air
         {
             ptr = std::make_shared<ideal_gas>("AIR");
             print_only_pid<0>(std::cerr)<<"        ch: ideal_gas(AIR)"<<"\n\n";              
         }             
         else if(s[0] == "ideal_gas" && (s[1] == "h2o" || s[1] == "H2o" || s[1] == "H2O"))                   /// ideal_gas    h2o
         {
             ptr = std::make_shared<ideal_gas>("H2O");
             print_only_pid<0>(std::cerr)<<"        ch: ideal_gas(H2O)"<<"\n\n";
         }             
         else if(s[0] == "ideal_gas" && (s[1] == "co2" || s[1] == "Co2" || s[1] == "CO2"))                   /// ideal_gas    co2
         {
             ptr = std::make_shared<ideal_gas>("CO2");
             print_only_pid<0>(std::cerr)<<"        ch: ideal_gas(CO2)"<<"\n\n";
         }    
         else if(s[0] == "ideal_gas" && (s[1] == "custom" || s[1] == "Custom" || s[1] == "CUSTOM"))          /// ideal_gas    custom
         {
             double molar_mass(0.0), gamma(0.0);
             for(int i=0; i<2; i++)
             {
                read_one_line(file, s);
                if(s[0] == "molar_mass")     molar_mass = stod(s[1]);            /// molar_mass    --
                if(s[0] == "gamma")               gamma = stod(s[1]);            ///      gamma    -- 
             }   
             ptr = std::make_shared<ideal_gas>(molar_mass, gamma);
             print_only_pid<0>(std::cerr)<<"        ch: ideal_gas(custom) with molar_mass: "<<molar_mass<<" and gamma: "<<gamma<<"\n\n";
         }   
         else if(s[0] == "stiffened_gas")                   /// stiffened gas
         {
             double molar_mass(0.0), gamma(0.0), p_inf(0.0);
             for(int i=0; i<3; i++)
             {
                read_one_line(file, s);
                if(s[0] == "molar_mass")     molar_mass = stod(s[1]);            /// molar_mass    --
                if(s[0] == "gamma")               gamma = stod(s[1]);            ///      gamma    -- 
                if(s[0] == "p_inf")               p_inf = stod(s[1]);            ///      gamma    --
             }         
             ptr = std::make_shared<stiffened_gas>(molar_mass,gamma,p_inf);
             print_only_pid<0>(std::cerr)<<"        ch: stiffened gas"<<"\n\n";
         }         
         else if(s[0] == "custom")                                                                      /// custom material with user defined 
         {                                                                                              /// rho, mu, cp, kappa, alpha, beta
             print_only_pid<0>(std::cerr)<<"        ch: custom"<<"\n";            
             read_custom_ch(file, s, props);                          
             return; 
         }                  
         else if(s[0] == "}")
         {    
            props.comp_ptrs().push_back(ptr);
            return;
         }  
     }
  }      











  /**
      This function reads custom ch. This is called from "read_ch" function.  
      After reading from the file a shared pointer of type "base_component" with address of the 
      object of "custom_chemical" type is pushed to comp_ptrs_ vector of props
      Here run time polymorphism is used.
  */
  template<typename T>
  void read_custom_ch(std::ifstream& file, std::vector<std::string>& s, T& props)
  {
     double rho(0.0), mu(0.0), cp(0.0), alpha(0.0), beta(0.0), kappa(0.0);
      
     while(file)
     {
         read_one_line(file, s); 
      
          if(s[0] == "rho")
         {
            rho = stod(s[1]);
            print_only_pid<0>(std::cerr)<<"            rho: "<<rho<<"\n";
         }               
         else if(s[0] == "mu")
         {
            mu = stod(s[1]);
            print_only_pid<0>(std::cerr)<<"            mu: "<<mu<<"\n";
         }               
         else if(s[0] == "cp")
         {
            cp = stod(s[1]);             
            print_only_pid<0>(std::cerr)<<"            cp: "<<cp<<"\n";
         }  
         else if(s[0] == "kappa")
         {
            kappa = stod(s[1]);   
            print_only_pid<0>(std::cerr)<<"            kappa: "<<kappa<<"\n";
         }  
         else if(s[0] == "alpha")
         {
            alpha = stod(s[1]);             
            print_only_pid<0>(std::cerr)<<"            alpha: "<<alpha<<"\n";
         }  
         else if(s[0] == "beta")
         {
            beta = stod(s[1]);             
            print_only_pid<0>(std::cerr)<<"            beta: "<<beta<<"\n\n";
         }  
         else if(s[0] == "}")
         {    
            std::shared_ptr<base_component> ptr = std::make_shared<custom_chemical>(rho, mu, cp, kappa, alpha, beta);
            props.comp_ptrs().push_back(ptr);
            return;
         }   
     }               
  }

     
};


}

#endif
