
! This module  is used for 18[2346]W calculations with the cwg2.int interaction.   The sps file
! specifies a large number of orbital and blocks high orbitals for protons and blocks low orbitals for neutrons. 
! This option implements the idea that the
! low, filled, neutron orbitals are actually treated as filled in density matrix generation,
! restoring isospin symmetry for the density matrix.    
!
! Optional dxc readback. The .wfn and basis always use the original particles.
! In the larger common space, every possible proton has an occupied neutron
! partner. T_- therefore annihilates each determinant, so T = -Tz.
!
module density_core
  implicit none
  private
  public :: read_density_core, set_core_limits, reduce_density_core
  logical, public, protected :: core_readback = .false.
  integer, public, protected :: core_neutrons = 0, core_2t = 0
  logical, allocatable :: filled(:)

contains
  subroutine core_error(message)
    use bmpi_mod
    implicit none
    character(*), intent(in) :: message
#ifdef _MPI
    call BMPI_ERR(message)
#else
    print *, message
#endif
    error stop 1
  end subroutine

  subroutine read_density_core()
    use nodeinfo, only: iproc
    use bmpi_mod
    use io, only: auto_input, autoinputfile
    use wfn_mod, only: wfn_read_version
    use W_info, only: argWPmax, argWNmax
    use system_parameters, only: np
    use sporbit, only: numorb, orbqn, isoflag, spinless, allsameW
    implicit none
    integer :: unit, stat, ierr, n, k, a, ids(numorb(2))
    character(4096) :: line

    core_readback = .true.
    if (allsameW .or. spinless .or. any(np < 0)) &
      call core_error('dxc requires W-truncated nucleon particle states.')
    if (numorb(1) /= numorb(2) .or. .not.isoflag) &
      call core_error('dxc requires matching proton and neutron orbit lists in isospin format.')
    do a = 1,numorb(1)
      associate(p => orbqn(1,a), ntr => orbqn(2,a))
        if (p%nr /= ntr%nr .or. p%l /= ntr%l .or. p%j /= ntr%j .or. p%par /= ntr%par) &
          call core_error('dxc requires the same proton and neutron orbits in the same order.')
      end associate
    end do

    if (iproc == 0) then
      unit = 5
      if (auto_input) unit = autoinputfile
      ! Version 2 already supplied all three limits in W_info. Do not
      ! consume or record an extra command before the filled-orbit list.
      if (wfn_read_version == 1) then  ! If original version wfn file.
        ! Hack for version 1 wfn files which don't carry the truncation info, grab from autoinput.bigstick
        print *, 'Version 1 .wfn: original proton and neutron W limits (for y repeat the total twice)'
        read(unit,'(a)',iostat=stat) line
        if (stat == 0) read(line,*,iostat=stat) argWPmax, argWNmax
        if (stat /= 0 .or. min(argWPmax,argWNmax) < 0) call core_error('dxc requires two nonnegative W limits.')
        if (.not.auto_input) write(autoinputfile,*) argWPmax, argWNmax, ' ! version 1 proton and neutron W limits'
      end if
      print *, 'Number of filled neutron orbits followed by their indices (0 for uncorrected p/n)'
      ids = 0
      n = -1
      read(unit,'(a)',iostat=stat) line
      if (stat == 0) read(line,*,iostat=stat) n
      if (stat /= 0 .or. n < 0 .or. n > size(ids)) call core_error('Invalid dxc orbit count.')
      if (n > 0) read(line,*,iostat=stat) k, ids(1:n)
      if (stat /= 0) call core_error('Missing dxc orbit indices.')
      if (.not.auto_input) then
        write(autoinputfile,*) n, ids(1:n), ' ! filled neutron orbits'
      end if
    end if
#ifdef _MPI
    if (wfn_read_version == 1) then
      ! part 2 of hack is to send to all ranks.
      call BMPI_BCAST(argWPmax,1,0,MPI_COMM_WORLD,ierr)
      call BMPI_BCAST(argWNmax,1,0,MPI_COMM_WORLD,ierr)
    end if
    call BMPI_BCAST(n,1,0,MPI_COMM_WORLD,ierr)
    if (n > 0) call BMPI_BCAST(ids,n,0,MPI_COMM_WORLD,ierr)
#endif
    if (n == 0) return
    allocate(filled(numorb(2)))
    ! mark orbitals we are filling as a neutron core and count the number of filled neutrons.
    filled = .false.
    do k = 1,n
      a = ids(k)
      if (a < 1 .or. a > size(filled)) call core_error('dxc orbit index out of range.')
      if (filled(a)) call core_error('Duplicate dxc neutron orbit.')
      filled(a) = .true.
      core_neutrons = core_neutrons + orbqn(2,a)%j + 1
    end do
    core_2t = np(2) + core_neutrons - np(1)
    if (core_2t <= 0) call core_error('dxc requires a neutron-rich embedding with T > 0.')
  end subroutine

  subroutine set_core_limits(total)
    use nodeinfo, only: iproc
    use io, only: resultfile, occresultfile, writeout
    use system_parameters, only: np, phconj
    use sporbit, only: orbqn
    use spstate, only: spsqn, nsps
    use W_info, only: minW, maxW, argWmax, argWPmax, argWNmax
    use wfn_mod, only: wfn_read_version
    implicit none
    integer, intent(in) :: total
    integer :: a, it, i, left, limit(2)

    ! Match getWlimits: the arguments are excitation increments, while
    ! maxW holds the absolute weights. A species cap may exceed the sum cap.
    if (argWmax /= total .or. min(argWmax,argWPmax,argWNmax) < 0) &
      call core_error('dxc found invalid or inconsistent W limits in the wave function.')
    if (wfn_read_version == 1 .and. max(argWPmax,argWNmax) > total) &
      call core_error('dxc W limit exceeds the saved total excitation.')
    maxW = minW + min(argWmax, [argWPmax,argWNmax])
    if (iproc == 0 .and. writeout) write(resultfile,*) 'Proton and neutron excitation limits = ', maxW-minW
    if (core_neutrons == 0) return
    if (any(phconj)) call core_error('Particle-hole conjugation is unsupported in dxc.')

    ! Upper bound on a single occupied W after reserving the lightest
    ! np(it)-1 substates of that species, in minmax_W order.
    limit = maxW
    do it = 1,2
      left = np(it)-1
      do i = 1,nsps(it)
        if (left <= 0) exit
        if (spsqn(it,i)%w == 99) cycle
        limit(it) = limit(it) - spsqn(it,i)%w
        left = left-1
      end do
    end do
    do a = 1,size(filled)
      if (filled(a)) then
        if (np(2) > 0 .and. orbqn(2,a)%w /= 99 .and. orbqn(2,a)%w <= limit(2)) &
          call core_error('dxc cannot fill an orbit accessible to active neutrons.')
      else
        if (np(1) > 0 .and. orbqn(1,a)%w /= 99 .and. orbqn(1,a)%w <= limit(1)) &
          call core_error('dxc requires a filled neutron partner for every accessible proton orbit.')
      end if
    end do
    if (iproc == 0 .and. writeout) then
      call describe_core(resultfile)
      call describe_core(occresultfile)
      call describe_core(6)
    end if
  end subroutine

  subroutine describe_core(unit)
    use system_parameters, only: np
    implicit none
    integer, intent(in) :: unit
    integer :: a
    write(unit,*) 'Filled neutron orbits ', pack([(a,a=1,size(filled))],filled)
    write(unit,*) 'Active Z, N = ',np,'  Added neutrons = ',core_neutrons
    write(unit,*) 'Embedded Z, N = ',np(1),np(2)+core_neutrons,'  2T, 2Tz = ',core_2t,-core_2t
  end subroutine

  subroutine reduce_density_core(rho, jt, ji, diagonal)
    use sporbit, only: orbqn
    implicit none
    real(8), intent(inout) :: rho(:,:,0:)
    integer, intent(in) :: jt, ji  ! rank K, doubled initial spin
    logical, intent(in) :: diagonal
    integer :: a, b
    real(8) :: p, n, f0, f1

    ! The closed shell is a scalar and acts as the identity on active states.
    if (diagonal .and. jt == 0) then
      do a = 1,size(filled)
        if (filled(a)) rho(a,a,1) = rho(a,a,1) + sqrt((ji+1.0d0)*(orbqn(2,a)%j+1.0d0))
      end do
    end if

    ! Ken: This is where we actually restore the isospin symmetric form of the density matrix.
	! This is a simple linear combination of the proton/neutron format densities.
	! proton densities are used directly.  core_2t is  valenceNeutrons + coreNeutrons - valenceProtons
	! This is all we need to convert to isospin densities.
    ! Same normalization as coupled_densities for Ti=Tf=T, Tz=-T.
    ! <T,-T;1,0|T,-T> = -sqrt(T/(T+1)), giving the neutron-minus-proton sign.
    f0 = sqrt((core_2t+1.0d0)/2.0d0)
    f1 = sqrt((core_2t+1.0d0)*(core_2t+2.0d0)/(6.0d0*core_2t))
    do b = 1,size(rho,2)
      do a = 1,size(rho,1)
        p = rho(a,b,0)
        n = rho(a,b,1)
        rho(a,b,0) = f0*(p+n)
        rho(a,b,1) = f1*(n-p)
      end do
    end do
  end subroutine
end module density_core

!
! coupled one-body density matrices calculated FROM wavefunctions
!  
module densities
  use precisions
  implicit none

  real(kind=obs_prec), allocatable,target   :: p1bopme(:,:), n1bopme(:,:)
  logical :: pndensities    ! flag to denote printing out densities in proton-neutron formalism
                            ! added March 2017 to 7.7.5 
							
!.... ADDED in 7.8.2 to make using time-reversal easier, also writing out

 type densitypack
	 integer :: Jmin,Jmax
	 logical,allocatable :: zeroflag(:)
	 logical :: filled

	 real(kind=obs_prec),allocatable :: denmat(:,:,:,:) ! denmat(J,a,b,T)
	 
 end type densitypack
 
! logical :: usedensitybag = .true.     ! IF TRUE then use new density master routines
 										! automatically uses symmetry and writes out
										! DEPRECATED in 7.10.9
 logical, parameter :: usesymmetry = .false.   ! signals to only do i->f for i >= f FOR OLD ROUTINE
 logical :: writeunformatted1bden = .false.   ! if TRUE then write out as unformatted TO BE ADDED
  
 type (densitypack), allocatable,target :: densitybag(:,:)   ! densitybag(istate,fstate) ! note this is slightly backwards
 
 							
   contains
!
! Master routine for coupling density matrices
!
! from Edmonds "Angular momentum in quantum mechanics," Eq. (5.4.1)
!
!(Jf || O_K || Ji) = [Jf] ( Ji Mi, KM | Jf Mf)^-1 ( Jf Mf | O_KM | Ji Mi)
!
!For the density matrices I used the definition e.g. of Haxton and Donnelly:

!rho_K(a^+b) =  [K]^-1  (Jf || (a^+ b)_K || Ji)
!
!the advantage of  this definition is that the expectation value is just 
!the density matrix x the reduced matrix elements.
!
!Special case: number operator:  One can easily see that 

!rho(a^+a) =  sqrt( 2 Jf +1 )/ sqrt(2 j_a + 1) n(a)

!If one includes isospin then

!rho(a^+a) =  [ sqrt(2 Jf +1) sqrt(2 Tf +1)] / sqrt(2*(2 j_a +1 )) * n(a)
!
!
! NOTE: To save time/space we usually (starting in 7.6.0) compute i->f with i>=f
! and can use the symmetry
!
!  rho_K(a^+b,Ji->Jf) = rho_K(b^+a, Jf->Ji) x (-1)^(ja-jb + Ji-Jf)
!                       if isospin included, then also factor of (Ti-Tf)

!======================================================
! rewritten in 7.3.8 to allow for different particle spaces for protons, neutrons
!
!  CALLED BY
!  density1b_from_oldwfn
!  density1b_output 

  subroutine coupled_densities(Jt,Ji,Ti,Jf,Tf,Jzz,Tz,zeroflag, ndim,denmat)
  use density_core, only: core_neutrons
  use system_parameters
  use sporbit
  use spstate
!  use densities
  use haiku_info
  use precisions
  use nodeinfo
  use bmpi_mod
  
  implicit none
  integer Jt, Tt      ! J, T of transition operator
  integer Ji,Ti       ! initial wfn J, T 
  integer Jf,Tf       ! final wfn J, T
  integer Jzz          ! of wfns
  integer Tz          ! = (Z -N )/2
  integer it
  logical zeroflag     ! flag to indicate no matrix elements possible
  integer:: ndim        ! dimensions of coupled density matrices
  real(8) denmat(ndim,ndim,0:1)
  real cleb
  real(8) cg,cgt
  integer a,b,ja,ma,jb,mb
  integer :: mya,myb
  integer ia,ib
  integer asps,ath,bsps,bth,asgn,bsgn
  integer iphase,tsign
  real, parameter :: cgtol = 5.0e-5 ! 1.0e-2 ! changed in 7.10.8 due to tiny clebsch (7 1, 10 0 | 7 1) previously 5.0e-6
  logical altflag
 real(kind=obs_prec), pointer :: x1bopme(:,:)
 integer :: ierr
 !....................................................................


  denmat(:,:,:) = 0.0

  cg = cleb(Ji,Jzz,2*Jt,0,Jf,Jzz)
  cg = cg*sqrt(float(2*Jt+1)) /sqrt(float( (jf+1)))
  if(abs(cg) < cgtol)then
     zeroflag = .true.
     return
  else
    zeroflag = .false.
  endif
do it = 1,2
  if(npeff(it) ==0)cycle
  if(it==1)then
      x1bopme => p1bopme
      tsign = 1
  else
      x1bopme => n1bopme
      tsign =-1
  end if
  do asps = 1, nhsps(it)+nhsps(-it)
     if(asps > nhsps(-it))then
         ia = asps - nhsps(-it)
         ath = it
         asgn = 1
     else
         ia = asps
         ath = -it
         asgn = -1
     endif

     a = hspsqn(ath,ia)%orb
     ja= hspsqn(ath,ia)%j
     ma= hspsqn(ath,ia)%m
     do bsps = 1, nhsps(it)+nhsps(-it)
        if(bsps > nhsps(-it))then
           ib = bsps - nhsps(-it)
            bth = it
           bsgn = 1
        else
           ib = bsps
           bth = -it
           bsgn = -1
        endif
        b = hspsqn(bth,ib)%orb
		
!		if(phconj(it))then
!			mya=b
!			myb=a
!		else
			mya=a
			myb=b
!		end if

        jb= hspsqn(bth,ib)%j
        mb= hspsqn(bth,ib)%m
        if( ma /= mb) cycle
        if(Jt > (ja + jb)/2 )cycle
        if(Jt < abs(ja - jb)/2 ) cycle
        iphase = (-1)**( (jb -mb)/2)
        ! dxc first needs angular-momentum reduced proton and neutron columns.
        if(isoflag .and. .not. pndensities .and. core_neutrons == 0)then
           do tt = 0,1
               cgt = cleb(Ti,Tz,2*Tt,0,Tf,Tz)
			   cgt = cgt* sqrt(float(2*Tt+1)/float(Tf+1))
               if(abs(cgt) < cgtol)cycle
        denmat(mya,myb,tt) = denmat(mya,myb,tt) + real(cleb(ja,ma,jb,-mb,2*Jt,0)*iphase,8) & 
            * tsign* x1bopme(ia*asgn,ib*bsgn)*real(cleb(1,tsign,1,-tsign,2*Tt,0),8) /(cgt)
           end do
         else
            denmat(mya,myb,it-1) = denmat(mya,myb,it-1)+ real(cleb(ja,ma,jb,-mb,2*Jt,0)*iphase,8) & 
            *  x1bopme(ia*asgn,ib*bsgn)
!			print*,it,x1bopme(ia*asgn,ib*bsgn),ja,ma,jb,mb
         endif

      end do  ! bsps
   enddo  ! asps
end do
denmat =denmat/cg
   return
  end subroutine coupled_densities
  
!=====================================================      
end module densities
