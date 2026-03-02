

  int nb_dofs_f = 1+dim;  
  

  //------------------ mesh building --------------------------------------------------------------------
  print_only_pid<0>(std::cerr)<< "FLUID MESH\n";
  double mesh_read_start = MPI_Wtime();
  Mesh<dim> fluid_mesh(setup.mesh_file(), nb_dofs_f, setup);
  print_only_pid<0>(std::cerr)<<"Mesh reading took: "<<std::setprecision(setup.precision()) << MPI_Wtime()-mesh_read_start<<" s\n\n";



  //-----------------fluid props------------------------------------------
  fluid_properties fluid_props;

  //-----------------------------------------maps-------------------------------------------
  epetra_maps fluid_maps(fluid_mesh);
  
  //----------------------------------------dofs state-----------------------------------------------------  
  auto fluid_dof_state = std::make_unique<dof_state>(fluid_maps.state_map()->NumMyElements(), 2);
  auto fluid_dot_dof_state = std::make_unique<dof_state>(fluid_maps.state_map()->NumMyElements(), 2);
  
  //---------------------------------------model--------------------------------------------
  model<dim> fluid_model(fluid_mesh, *fluid_dof_state, fluid_maps, setup);  
  model<dim> fluid_dot_model(fluid_mesh, *fluid_dot_dof_state, fluid_maps, setup);  

  //----------------------------------------ic bc-------------------------------------------
  using fluid_ic_bc_type = fluid_ic_bc<dim>;
  fluid_ic_bc_type fluid_ic_bc;
  
  //----------------------------------------dofs ic bc------------------------------------------
  using fluid_dofs_ic_bc_type = fluid_dofs_ic_bc<fluid_ic_bc_type, dim>;
  fluid_dofs_ic_bc_type fluid_dofs_ic_bc(fluid_model, fluid_ic_bc, fluid_dot_model);
  
  //--------------pressure profile-----------------------------------------------------
  using pressure_profile_type = pressure_profile_sc<fluid_ic_bc_type, dim>;  
  pressure_profile_type pressure_profile(fluid_ic_bc, fluid_model, fluid_props);
  
  if(fluid_ic_bc.custom_pressure_profile())
     fluid_ic_bc.set_custom_pressure_profile(fluid_model, fluid_props);
    
  //---------------------updater------------------------------------------------------
  dofs_updater fluid_updater(setup);
      
  //--------------------linear system-------------------------------------------------
  linear_system fluid_lp(fluid_model);
  
        
  //--------------------linear solver----------------------------------------------------
  belos_linear_solver fluid_ls_solver(setup); 

  //---------------------non linear residual check-------------------------------------------
  residual_check fluid_res_check;
  
  //------------------------integral---------------------------------------------------------  
  using fluid_integral_type = fluid<fluid_ic_bc_type, dim>;
  fluid_integral_type fluid_integral(fluid_ic_bc, fluid_props, fluid_model); 

  //-------------------------assembly--------------------------------------------------------
  fluid_assembly<fluid_integral_type, fluid_dofs_ic_bc_type, dim> fluid_assembly;

  // ------------------parallel I/O---------------------------------------------------  
  IO fluid_io(*fluid_maps.state_map(), *fluid_maps.dof_map());
















  //------------------ mesh building --------------------------------------------------------------------
  print_only_pid<0>(std::cerr)<< "HEAT EQUATION MESH\n";
  double mesh_read_start_T = MPI_Wtime();
  Mesh<dim> T_mesh(setup.mesh_file(), 1, setup);
  print_only_pid<0>(std::cerr)<<"Mesh reading took: "<<std::setprecision(setup.precision()) << MPI_Wtime()-mesh_read_start_T<<" s\n\n";
  

  //-----------------props------------------------------------------
  heat_eq_properties T_props;

  
  //----------------------maps--------------------------------------------------------------------------
  epetra_maps T_maps(T_mesh);
  
  
  //-------------------- dofs state---------------------------------------------------------------------
  auto T_dof_state = std::make_unique<dof_state>(T_maps.state_map()->NumMyElements(), 2);
  auto T_dot_dof_state = std::make_unique<dof_state>(T_maps.state_map()->NumMyElements(), 2);
  
  
  //-------------------- model  ----------------------------------------------------------------
  model<dim> T_model(T_mesh, *T_dof_state, T_maps, setup);
  model<dim> T_dot_model(T_mesh, *T_dot_dof_state, T_maps, setup);
  
  
  //-------------------- ic bc  -------------------------------------------------------------------
  using T_ic_bc_type = T_ic_bc<dim>;
  T_ic_bc_type T_ic_bc;
  
  //----------------------------------------dofs ic bc---------------------------------------------------------
  using T_dofs_ic_bc_type = T_dofs_ic_bc<T_ic_bc_type, dim>;
  T_dofs_ic_bc_type T_dofs_ic_bc(T_model, T_ic_bc, T_dot_model);
  
  
  //------------------- updater  --------------------------------------------------------------
  dofs_updater T_updater(setup);
  
  
  //---------------- linear system ---------------------------------------------------------
  linear_system T_lp(T_model);
  
  
  //---------------- linear solver -------------------------------------------------------
  belos_linear_solver T_ls_solver(setup);
  
  
  //--------------non linear residual check-------------------------------------------------
  residual_check T_res_check;
  
  
  //--------------------integral  ----------------------------------------------------------
  using T_integral_type = T<T_ic_bc_type, dim>;
  T_integral_type T_integral(T_ic_bc, T_props, T_model);
  
  
  //------------------ assembly  -----------------------------------------------------------
  using T_assembly_type = T_assembly<T_integral_type, T_dofs_ic_bc_type, dim>;
  T_assembly_type T_assembly;
  
    
  // ------------------parallel I/O--------------------------------------------------------
  IO T_io(*T_maps.state_map(), *T_maps.dof_map());



