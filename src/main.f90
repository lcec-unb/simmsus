!*************************************************!
!                  SIMMSUS                        !
! SUBROUTINE: main                                !
! Last update: 16/07/2023                         !
!*************************************************!

! Module wrapping the main simulation routine

module main_module
implicit none
contains

subroutine main
  use variables
  use subroutines
  use periodic_interactions_module
  use diagnostics
  
  implicit none

 ! Local variables (not declared in module variables)
 
  integer :: i, j, q, k, m
  integer :: nsplit                    
  real    :: erromag                   
  real    :: modulodipolo
  real    :: applied_field(3)
  real    :: omega_inf                 ! half of the vorticity of the undisturbed flow (x)
  ! Pre-calibrated numerical variables
  nb        = 125         ! number of phiscal cells for periodic interactions
  ! rotational Stokes number: without particle inertia the angular velocity
  ! follows the torque and the flow without delay (Str = 0, see resomega)
  if (inertia) then
    Str     = 1.0E-01
  else
    Str     = 0.0
  end if
  shearratei = shearrate  ! shear-rate
  Per       = (4.0/3.0)*Pe ! rotational Peclet number

  ! "estatica" = TRUE: Monte carlo simulation (number of time-steps = 2)
  ! "estatica" = FALSE: Dynamic simulation (number of time-steps = time/dt)
  if (estatica) then
    npast = 2
  else
    npast = tempo/dt
  end if

  ! Number of random numbers used in each time-step
  nnr = 3*N*rea

  ! Allocating variables in the memory
  call allocatevariables

  ! File units of the output files
  call define_units

  ! Coefficients of the dipolar forces and torques (time-scale dependent)
  call dipolar_prefactors

  ! Defining number formats for the output files
1012 format(E11.4e2,3x,E11.4e2,3x,E11.4e2,3x,E11.4e2,3x,E11.4e2,3x,E11.4e2)
2024 format(E11.4e2,3x,E11.4e2,3x,E11.4e2,3x,E11.4e2,3x,E11.4e2,3x,E11.4e2,3x,E11.4e2)
2025 format(E15.8e2,3x,I4,6(3x,E15.8e2))

  ! Cleaning some important variables
  X  = 0.0
  U  = 0.0
  aux1 = 0.0
  aux2 = 0.0
  aux3 = 0.0
  Di = 0.0
  nr = 0.0
  FORCAS = 0.0
  FT = 0.0
  shear_offset = 0.0

  ! Defining the size of the particles
  call particle_distribution

  ! Calculating the size of the simulation box
  call box_size

  ! Creating the initial particle distribution
  call initial_condition

  ! Creating the files to write the results
  if (.not. continua) then
    call gera_arquivos(posicao, velocidade, rea)
  end if

  ! Defining local simulation parameters
  call ewald_parameters ! convergence parameter and reciprocal lattice

  ! Pre-tabulação e estrutura periódica
  k = 0
  if (periodicidade) then
    call tabelagreen(qsi, l, nb, nbr, h)
    call estrutura_periodica(k)
  end if

  ! Dipolos iniciais
  if (magpart) then
    if (.not. continua) then
      call dipole_distribution(Di, rea, N)
    end if
  end if

  print *,'*****************************************'
  print *,'*                                       *'
  print *,'*      INITIAL CONDITIONS GENERATED     *'
  print *,'*                                       *'
  print *,'*****************************************'
  print *,''

  call field_excitations

  ! Checking if we are continuing an old simulation or starting a new one
  if (continua) then
    iter = iter
    auxiliar_continua = npast
  else
    iter = 1
    auxiliar_continua = npast - 1
  end if
  aux_real = auxiliar_continua

  ! Printing initial fields of the local volume fraction
  if (printphi) then
    call campo_phi(rea, k)
  end if

  ! Beggining of the main loop
  print *,'*****************************************'
  print *,'*                                       *'
  print *,'*            SIMULATING                 *'
  print *,'*                                       *'
  print *,'*****************************************'
  print *,''

  do k = iter, auxiliar_continua

    k_real = k

    ! Updating the instant shear-rate
    if (shear) then
      if (oscillatory) then
        if (bifshear) then
          shearrate = gpvetor(k) * sin(freq*dt*k)
        else
          shearrate = shearratei * sin(freq*dt*k)
        end if
      end if
    end if

    ! Browniano
    if (browniano) then
      call brownian(k)
    end if

    ! Gravidade
    if (gravidade) then
      call gravity
    end if

    ! Repulsão/contato
    call repulsion

    ! Dipolar não-periódica
    if (magpart) then
      if (.not. fmagper) then
        call forca_magnetica
      end if
    end if

    ! Periodic dipolar forces (and torques): before the sum of forces
    if (fmagper) then
      call periodic_dipolar(k)
    end if

    ! Campo externo desativado aqui
    FORCAS(F_EXTERNAL,:,:,:) = 0.0

    ! Soma de forças
    call sum_forces

    ! Hydrodynamic interactions, with the total force of this step. Periodic
    ! torques are computed in the same call unless periodic_dipolar did it.
    ! With Brownian motion, the noise must be correlated by the hydrodynamic
    ! interactions (fluctuation-dissipation theorem)
    if (ligaih .and. browniano) then
      if (tmagper .and. .not. fmagper) call periodic_dipolar(k)
      call periodic_brownian_hydrodynamics
    else if (fmagper) then
      if (ligaih) call periodic_hydrodynamics(k)
    else if (periodicidade) then
      call periodic_interactions(k)
    end if

    ! Solving velocity (without HI)
    if (.not. ligaih) then
      if (inertia) then
!$OMP PARALLEL DO
        do j = 1, rea
          do i = 1, N
            call resvel(U(j,i,1), dt, St, FT(j,i,1))
            ! with shear, U relaxes to the local velocity of the fluid + force
            if (shear) then
              call resvel(U(j,i,2), dt, St, FT(j,i,2) + shearrate*X(j,i,3))
            else
              call resvel(U(j,i,2), dt, St, FT(j,i,2))
            end if
            call resvel(U(j,i,3), dt, St, FT(j,i,3))
          end do
        end do
!$OMP END PARALLEL DO
      else
        U = FT
      end if
    end if

    ! Recorded velocity: the velocity of the step without its Brownian part
    ! and without the imposed flow (added below). It is built from the other
    ! forces, not by subtraction, which would leave the rounding of the large
    ! Brownian force. With hydrodynamic interactions and Brownian motion it is
    ! set by periodic_brownian_hydrodynamics; with inertia the velocity is
    ! continuous and recorded whole
    if (velocidade) then
      if (ligaih) then
        if (.not. browniano) UR = U
      else if (inertia) then
        UR = U
        if (shear) UR(:,:,2) = UR(:,:,2) - shearrate*X(:,:,3)
      else if (browniano) then
        UR = 0.0
        do m = 1, N_FORCE_SLOTS
          if (m /= F_BROWNIAN) UR = UR + FORCAS(m,:,:,:)
        end do
      else
        UR = U
      end if
    end if

    ! Shear contribution (with inertia it is already in resvel: U is kept from
    ! one step to the next and adding it here would accumulate it)
    if (shear .and. (ligaih .or. .not. inertia)) then
!$OMP PARALLEL DO
      do j = 1, rea
        do i = 1, N
          U(j,i,2) = U(j,i,2) + shearrate*X(j,i,3)
        end do
      end do
!$OMP END PARALLEL DO
    end if

    ! Fluctuation mode
    if (leito) then
      do i = 1, rea
        usistema(i,1) = sum(U(i,:,1))/N
        usistema(i,2) = sum(U(i,:,2))/N
        usistema(i,3) = sum(U(i,:,3))/N
      end do

!$OMP PARALLEL DO
      do q = 1, rea
        do i = 1, N
          U(q,i,1) = U(q,i,1) - usistema(q,1)
          U(q,i,2) = U(q,i,2) - usistema(q,2)
          U(q,i,3) = U(q,i,3) - usistema(q,3)
        end do
      end do
!$OMP END PARALLEL DO
      ! the recorded velocity without the mean of its realization as well
      if (velocidade) then
        do q = 1, rea
          do m = 1, 3
            UR(q,:,m) = UR(q,:,m) - sum(UR(q,:,m))/N
          end do
        end do
      end if
    end if

    ! Displacement since the start, followed through the periodic boundaries
    ! and without the imposed flow, for the dispersion of the particles
    if (velocidade) then
      SD = SD + dble(dt)*U
      if (shear) SD(:,:,2) = SD(:,:,2) - dble(dt)*dble(shearrate)*X(:,:,3)
    end if

    ! Position update (Euler)
!$OMP PARALLEL DO
    do j = 1, rea
      do i = 1, N
        call respos(X(j,i,1), dt, U(j,i,1))
        call respos(X(j,i,2), dt, U(j,i,2))
        call respos(X(j,i,3), dt, U(j,i,3))
      end do
    end do
!$OMP END PARALLEL DO

    ! Periodic boundary condition (Lees-Edwards with shear)
    if (shear) call advance_shear_offset
    call periodic_boundary

    ! Data output in step k
    call writting_files(k, k_real)

    ! Rotational motion
     if (torque) then

      if (magpart) then
        if (.not. tmagper) then
          call torque_magnetico
        end if

        if (externo) then
          if (rotating) then
            call rotating_field(alpha, freqcampo*k*dt)
            
            applied_field(1)= 0.0
            applied_field(2)= sin(freqcampo*k*dt)
            applied_field(3)= cos(freqcampo*k*dt)

          else
            if (oscilacampo) then
              call torque_externo(alpha*campo(k))
            applied_field(1)= 0.0
            applied_field(2)= 0.0
            applied_field(3)= campo(k)
            else
              call torque_externo(alpha)
            applied_field(1)= 0.0
            applied_field(2)= 0.0
            applied_field(3)= 1.0
            end if
          end if
        end if
      end if

      ! Torque summation
      call sum_torques

      ! Angular velocities: relaxation to the torque + half of the vorticity of
      ! the undisturbed flow u = shearrate*z in y
      omega_inf = 0.0
      if (shear) omega_inf = -0.5*shearrate

      if (mistura) then
        nsplit = int(percentual * N)
        nsplit = max(0, min(N, nsplit))
        do j = 1, rea
          do i = nsplit + 1, N
            call resomega(W(j,i,1), dt, Str, Tt(j,i,1) + omega_inf)
            call resomega(W(j,i,2), dt, Str, Tt(j,i,2))
            call resomega(W(j,i,3), dt, Str, Tt(j,i,3))
          end do
        end do
      else
        do j = 1, rea
          do i = 1, N
            call resomega(W(j,i,1), dt, Str, Tt(j,i,1) + omega_inf)
            call resomega(W(j,i,2), dt, Str, Tt(j,i,2))
            call resomega(W(j,i,3), dt, Str, Tt(j,i,3))
          end do
        end do
      end if

      ! Dipole evolution
      if (mistura) then
        nsplit = int(percentual * N)
        nsplit = max(0, min(N, nsplit))
        do j = 1, rea
          do i = nsplit + 1, N
            call rotate_dipole(Di(j,i,:), W(j,i,:), dt)
          end do
        end do
      else
        do j = 1, rea
          do i = 1, N
            call rotate_dipole(Di(j,i,:), W(j,i,:), dt)
          end do
        end do
      end if

      ! Dipole normalization
      do j = 1, rea
        if (mistura) then
          nsplit = int(percentual * N)
          nsplit = max(0, min(N, nsplit))
          do i = 1, nsplit
            Di(j,i,1) = 0.0
            Di(j,i,2) = 0.0
            Di(j,i,3) = 0.0
          end do
          do i = nsplit + 1, N
            modulodipolo = (Di(j,i,1)**2.0 + Di(j,i,2)**2.0 + Di(j,i,3)**2.0)**0.5
            Di(j,i,1) = Di(j,i,1)/modulodipolo
            Di(j,i,2) = Di(j,i,2)/modulodipolo
            Di(j,i,3) = Di(j,i,3)/modulodipolo
          end do
        else
          do i = 1, N
            modulodipolo = (Di(j,i,1)**2.0 + Di(j,i,2)**2.0 + Di(j,i,3)**2.0)**0.5
            Di(j,i,1) = Di(j,i,1)/modulodipolo
            Di(j,i,2) = Di(j,i,2)/modulodipolo
            Di(j,i,3) = Di(j,i,3)/modulodipolo
          end do
        end if
      end do

      ! Nematic order calculation

      call nematic_order(rea, N, Di, applied_field, Smean, Sstd, ndir, nH, Q_out=Qrea)

      write(u_nematic,2024) k*dt, Smean, Sstd, ndir(1), ndir(2), ndir(3), nH

      ! Nematic tensor of each realization (used in the autocorrelation of Q)
      if (mod(k, n2) .eq. 0) then
        do j = 1, rea
          write(u_qtensor,2025) k*dt, j, Qrea(j,1), Qrea(j,2), Qrea(j,3), Qrea(j,4), Qrea(j,5), Qrea(j,6)
        end do
      end if
      

      ! Magnetization calculation
      if (grafmag) then
        call media_dipolo(Di, N, rea, magtempo(1,k), 1)
        call media_dipolo(Di, N, rea, magtempo(2,k), 2)
        call media_dipolo(Di, N, rea, magtempo(3,k), 3)

        ! Magnetization erro-bar
        do j = 1, rea
          do i = 1, N
            flutmag(i,j) = (Di(j,i,3) - magtempo(3,k))**2.0
          end do
        end do
        erromag = ((1.0/(N*rea)) * sum(flutmag))**0.5

        write(u_mag,2024) applied_field(1), applied_field(2), applied_field(3), magtempo(1,k), magtempo(2,k), magtempo(3,k), k*dt
        if (bifurcation) then
          if (k .gt. 2) then
            contfreqinteiro1 = ((k-1)*dt)/intervalo
            contfreqinteiro2 = (k*dt)/intervalo
          end if
          if (contfreqinteiro1 .ne. contfreqinteiro2) then
            multiplofreq = multiplofreq + 1
          end if
          write(u_bif0 + multiplofreq + 1, 2024) applied_field(1), applied_field(2), applied_field(3), magtempo(1,k), magtempo(2,k), magtempo(3,k), k*dt
        end if
      end if

      tempototal(k) = k*dt
    end if  ! torque

    ! Additional diagnostics (magnetization per realization, contacts, g(r))
    call diagnostics_step(k)

  end do  ! k loop

  call diagnostics_finalize

  ! Printing local volume fraction maps inside the simulation box
  if (printphi) then
    call campo_phi(rea, k)
  end if

  ! Closing files
  do j = 1, rea
    close(u_pos(j))
    close(u_vel(j))
    if (velocidade) close(u_disp(j))
  end do
  close(u_test)
  close(u_duffing)
  if (grafmag) then
    close(u_nematic)
    close(u_qtensor)
  end if

  ! Deallocating all matrices and vectors
  deallocate(X, STAT = DeAllocateStatus)
  deallocate(U, STAT = DeAllocateStatus)
  deallocate(FORCAS, STAT = DeAllocateStatus)
  deallocate(FT, STAT = DeAllocateStatus)
  deallocate(nr, STAT = DeAllocateStatus)
  deallocate(Tt, STAT = DeAllocateStatus)
  deallocate(Di, STAT = DeAllocateStatus)
  deallocate(aux1, STAT = DeAllocateStatus)
  deallocate(aux2, STAT = DeAllocateStatus)
  deallocate(aux3, STAT = DeAllocateStatus)
  deallocate(aux4, STAT = DeAllocateStatus)
  if (leito) then
    deallocate(usistema, STAT = DeAllocateStatus)
  end if
  if (grafmag) then
    deallocate(magtempo, STAT = DeAllocateStatus)
    deallocate(flutmag, STAT = DeAllocateStatus)
    deallocate(Qrea, STAT = DeAllocateStatus)
  end if
  deallocate(tempototal, STAT = DeAllocateStatus)
  if (agregado_inicial) then
    deallocate(centro_massa, STAT = DeAllocateStatus)
  end if
  deallocate(DIAM, STAT = DeAllocateStatus)
  deallocate(beta, STAT = DeAllocateStatus)
  deallocate(diarand, STAT = DeAllocateStatus)

  print *,''
  print *,'*****************************************'
  print *,'*                                       *'
  print *,'*   END OF THE PROCESSING MODULE        *'
  print *,'*                                       *'
  print *,'*****************************************'

end subroutine main

end module main_module
