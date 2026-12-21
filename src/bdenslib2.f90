!==================================
!
! file BDENSLIB2.f90
!
!  SUPPORT ROUTINES for one-body densities and applying one-body operators
!  count up operations, set up opbundles, and distribute work (if in MPI)
!
!
!==============================================================


!
! subroutine master_op_stat_den
!
! master subroutine for tracking statistics 
!        on operations between sectors
!
! started 8/2011 by CWJ @ SDSU
!
!  CALLED BY
!    density1b_output
!    density1b_from_oldwfn
!
!  SUBROUTINES CALLED:
!    count_Xop_stats
!    count_total_ops
!    subsectoropstats -- slated for obsolescence
!    getfragmentstats

! May 2020: THIS ROUTINE SEEMS TO NOT FILL any ops
subroutine master_op_stat_den

  use operation_stats
  use sectors
!  use flags3body
  implicit none

  interface
     subroutine count_Xop_stats(itx, is,fs,nops)   
     implicit none
     integer    :: itx
     integer    :: is,fs
     integer(8) :: nops
     end subroutine count_Xop_stats

  end interface

  integer is,fs
  integer(8) nops
  integer :: aerr

  if(.not.allocated(opstat)) then
     allocate ( opstat( nsectors(1), nsectors(1) ) , stat=aerr )
     if(aerr /= 0) call memerror("master_op_stat_den")
  end if
  opstat(:,:)%nopP = 0
  opstat(:,:)%nopN = 0
  opstat(:,:)%nopPP = 0
  opstat(:,:)%nopNN = 0
  opstat(:,:)%nopPPP = 0
  opstat(:,:)%nopNNN = 0
  opstat(:,:)%nopPN = 0
  opstat(:,:)%nopPPN = 0
  opstat(:,:)%nopPNN = 0  
  opstat(:,:)%nopSPE = 0

  do is = 1,nsectors(1)
     do fs = 1,is    ! this ordering is mandatory in bigstick

        call count_Xop_stats(1,is,fs,nops)
        opstat(is,fs)%nopP = nops
        opstat(fs,is)%nopP = nops

        call count_Xop_stats(2,is,fs,nops)
        opstat(is,fs)%nopN =  nops
        opstat(fs,is)%nopN =  nops
		
     end do
  end do
  call count_total_ops
!  call subsectoropstats  ! MAY GO AWAY
!  call getfragmentstats1body


  return

end subroutine master_op_stat_den

!===============================================================
!
! subroutine count_Xop_stats
!
! counts operations between two sectors
!
! INPUT:
!   is = initial (proton) sector 
!   fs = final (proton) sector
!  itx = species (P or N )
!
! OUTPUT:

!   nops  = # of noperations
!
subroutine count_Xop_stats(itx, is,fs,nops)

  use sectors
  use jumpNbody
  use system_parameters

  implicit none
  integer    :: itx
  integer    :: is,fs
  integer(8) :: nops

  integer    :: xsj  ! sector jump
  integer    :: ity
  integer(8) :: ncsd    ! # of conjugate SDs
  integer    :: csj    ! conjugate sector(jumps)
  integer    :: ic
  integer    :: cs
  integer(8) :: njumps

  ity = 3 -itx

  nops = 0
  if(np(itx) < 2)return

!  if(itx == 2 .and. is /= fs)return   ! NN can't change proton sector

!..... LOOP OVER SECTOR JUMPS......... 

  do xsj = 1,x2bjump(itx)%nsectjumps
     if ( itx == 1)then   ! p -sector jumps
         if(    is == x1bjump(itx)%isector(xsj) .and.  & 
                fs == x1bjump(itx)%fsector(xsj) ) then
            njumps = x1bjump(itx)%sjmp(xsj)%njumps
            ncsd = 0

!.............COUNT UP CONJUGATE SPECTATOR SDs

            do ic = 1,x1bjump(itx)%csjmp(xsj)%ncjmps  ! loop over conjugate sectors
                 cs = x1bjump(itx)%csjmp(xsj)%cjump(ic)
                 ncsd = ncsd + xsd(ity)%sector(cs)%nxsd
            end do
            nops = nops + njumps*ncsd
         endif

     else   ! N sector-jumps
         do ic = 1,x1bjump(itx)%csjmp(xsj)%ncjmps
            cs = x1bjump(itx)%csjmp(xsj)%cjump(ic)
            njumps = x1bjump(itx)%sjmp(xsj)%njumps

            if(cs == is .and. cs == fs) then
              ncsd =xsd(ity)%sector(cs)%nxsd
              nops = nops + njumps*ncsd
            end if

         end do

     end if

  end do ! xsj

  return

end subroutine count_Xop_stats
!=================================================================
!
!  master routine for parallel distribution for work for one-body density matrices,
!  apply one-body operators; added in 7.6.8 (July 2016)
!
!  CALLED BY:
!     density1b_output
!     applicator1b
!
!  SUBROUTINES CALLED:
!     master_op_stat_den
!     density_bundles_setup
!     getfragmentstats1body counts jump applications per ordered pair.
!     draftnodal4applyonebody assigns ranks or recovers the existing map.
!     distro_opbundles_over_fragments_onebody_ALT partitions each pair.
!     setnodaltribution / setnodaltribution_alt or checknodaltribution
!     setMPIlimits4densities
!
subroutine master_para_distribute_onebody
	
	use jumpNbody
!	use recruiter
	use para_main_mod
	use para_util_mod
	
	use fragments
	use nodeinfo
	use io
	use opbundles
	implicit none
	
	onebodyonly = .true.
	if(.not.allocated(opbundlestart))allocate(opbundlestart(0:nprocs-1))
	if(.not.allocated(opbundleend))allocate(opbundleend(0:nprocs-1))
	
    call master_op_stat_den()    	

	call density_bundles_setup(.false.)		
    call getfragmentstats1body(.false.)
    call draftnodal4applyonebody
    call distro_opbundles_over_fragments_onebody_ALT

	if(auto_readin .or. modeldensities)then
        if(nfragments == 1)then
            call setnodaltribution_alt
        else
            ! Use the planned counts even for ranks with no local bundles.
            call setnodaltribution
        end if
    else
        call checknodaltribution
    end if

    call setMPIlimits4densities()   
	
	return
end subroutine master_para_distribute_onebody
!========================================================================
!
!  routine to handle actual distribution of (one-body) opbundles for parallel work
!  added in 7.6.8 (July 2016)
!
!  overall goal is to divide up the jumps as evenly as possible 
!
!  assign start/stop of opbundles on each MPI process /node
!  specifically, using information in opfragstat, fill arrays opbundlestart/opbundleend
!
subroutine distro_opbundles_over_fragments_onebody
	
    use fragments
!	use recruiter	
    use para_util_mod

	use opbundles
	use nodeinfo
	use bmpi_mod
	use io
    implicit none
	
	integer :: ifrag,ffrag
	integer :: myprocs,localproc,testproc,sumprocs
	integer :: ibundle, startopbundle,stopopbundle
	integer(8) :: localjumps,avgjumps,totjumps,jumpssofar
	integer :: ierr
	logical :: fixedprocs  ! = .true. if MPI processes/nodes already assigned

    if(nprocs==1)then
		if(.not.allocated(opbundlestart))print*,' WARNING opbundle start /stop not set '
		opbundlestart(0)=1
		opbundleend(0)=nopbundles
		return
	end if
	
	fixedprocs = .false.
	
!	if(iproc==0)print*,' nodal ',allocated(nodal),' allocated?  also: ',auto_readin
	if(.not.auto_readin .and. .not. modeldensities)then
		fixedprocs = .true.
		if(.not.allocated(nodal))then
			print*,' WARNING!  nodal is not allocated (1)'
			print*,' but it should already be set '
			stop
		end if
		
	end if
	localproc = 0
	
	opbundlestart(:)=0
	opbundleend(:)  =0
	sumprocs = 0
	do ifrag = 1,nfragments
		do ffrag = 1,nfragments
!................ NOW FOR THESE FRAGMENTS DISTRIBUTE THE ONE-BODY JUMPS EVENLY......
!                 FIND START, STOP OF OPBUNDLES
            if(fixedprocs)localproc = sumprocs 
            myprocs = opfragstat(ifrag,ffrag)%nnodes
!			if(fixedprocs .and. iproc==0)print*,' fragments ',ifrag,ffrag,' go from proc ',sumprocs,sumprocs + myprocs-1
			if(myprocs==0)cycle
			startopbundle = nopbundles+1
			stopopbundle = -1
			totjumps = 0
			do ibundle = 1,nopbundles
				if(opbundle(ibundle)%ifragment==ifrag .and. opbundle(ibundle)%ffragment==ffrag)then
					startopbundle = min(startopbundle,ibundle)
					stopopbundle = max(stopopbundle,ibundle)
					totjumps = totjumps + opbundle(ibundle)%njumps
				end if
			end do
!................. CHECK THERE ARE ACTUALLY FRAGMENTS ASSIGNED....			
            if(stopopbundle == -1)then
				if(fixedprocs)sumprocs = sumprocs + opfragstat(ifrag,ffrag)%nnodes
				if(fixedprocs .and. localproc > sumprocs)then
					if(iproc==0)print*,' somehow missed my mark too many procs ',localproc,sumprocs
				end if
			    cycle
			end if
!............. CHECK CONTIGUOUS.................
			
            do ibundle=startopbundle,stopopbundle
				if(opbundle(ibundle)%ifragment/=ifrag .and. opbundle(ibundle)%ffragment/=ffrag)then
					if(iproc == 0)then
 					  print*,' non contiguous opbundles assigned to fragments '
					   print*,' expect ',ifrag,ffrag,' between ',startopbundle,stopopbundle
					   print*,' but bundle ',ibundle,' has fragments ',opbundle(ibundle)%ifragment,opbundle(ibundle)%ffragment
				   end if
#ifdef _MPI
				   call BMPI_ABORT(MPI_COMM_WORLD,101,ierr)
#endif
				   stop
				end if
			end do			
			avgjumps = totjumps/myprocs
						
			localjumps = 0
			opbundlestart(localproc)=startopbundle
			if(localproc > 0 .and. localproc < nprocs-1)opbundleend(localproc-1)=startopbundle-1
			testproc = 1
			jumpssofar = 0
			do ibundle = startopbundle,stopopbundle
				if(opbundle(ibundle)%ifragment/=ifrag .or. opbundle(ibundle)%ffragment/=ffrag)then
					if(iproc==0)then
					   print*,' error in assigning bundles '
					   print*,ifrag,ffrag
					   print*,ibundle
				    endif
				end if

				localjumps = localjumps + opbundle(ibundle)%njumps
				jumpssofar = jumpssofar + opbundle(ibundle)%njumps
				
				if( localjumps > avgjumps)then
					if(testproc < myprocs-1)then   ! reset
					   opbundleend(localproc) = ibundle
					   localproc = localproc+1					
					   testproc = testproc+1					
					   if(ibundle < stopopbundle)then
					  	  opbundlestart(localproc)=ibundle+1
					   end if
					   localjumps = 0
!.... AFTER THIS POINT, READJUST THE DISTRIBUTION....		

                       avgjumps = (totjumps-jumpssofar)/(myprocs-testproc)
				   else
					   avgjumps=localjumps
				   end if
			   end if
			end do
			opbundleend(localproc)=stopopbundle
!............. CHECK IF NOT ALL PROCS USED...........................			

			localproc = localproc+1
			if(fixedprocs)sumprocs = sumprocs + opfragstat(ifrag,ffrag)%nnodes
			if(fixedprocs .and. localproc > sumprocs)then
				if(iproc==0)print*,' somehow missed my mark too many procs ',localproc,sumprocs
			end if
				
			
		end do   ! ffrag		
	end do  ! ifrag

	return
end subroutine distro_opbundles_over_fragments_onebody

!========================================================================
! KSM 21Dec2026 : more balanced, faster.
! Balance jump applications within each ordered fragment pair. All jumps
! in one bundle have the same number of spectator states. Cut only between
! jumps so each application is made once and every rank owns a single range.
subroutine distro_opbundles_over_fragments_onebody_ALT
    use fragments
    use opbundles
    use nodeinfo
    use bmpi_mod
    implicit none
    type(bund), allocatable :: balanced(:)
    integer :: ifrag,ffrag,first_rank,nranks,rank,workers,left,ib,last,out,ierr
    integer(8) :: remaining,jumps_left,cost,need,take,offset,available

    if(nprocs == 1)then
        opbundlestart(0) = 1
        opbundleend(0) = nopbundles
        return
    end if

    opbundlestart(:) = 0
    opbundleend(:) = 0
    first_rank = 0
    ib = 1
    out = 0
    do ifrag = 1,nfragments
        do ffrag = 1,nfragments
            nranks = opfragstat(ifrag,ffrag)%nnodes
            last = ib-1
            remaining = 0
            jumps_left = 0
            do while(last < nopbundles)
                associate (b => opbundle(last+1))
                    if(b%ifragment /= ifrag .or. b%ffragment /= ffrag)exit
                    if(b%njumps <= 0 .or. b%nops <= 0) goto 900
                    if(mod(b%nops,b%njumps) /= 0) goto 900
                    remaining = remaining + b%nops
                    jumps_left = jumps_left + b%njumps
                end associate
                last = last+1
            end do
            if(nranks > nprocs-first_rank .or. nranks < 0) goto 900
            if(nranks == 0 .and. (last >= ib .or. ifrag == ffrag)) goto 900

            ! Keep the original rank block, including any idle ranks. Reserve
            ! one jump for each later worker, even if it shares this bundle.
            workers = int(min(int(nranks,8),jumps_left))
            offset = 0
            do rank = first_rank,first_rank+workers-1
                opbundlestart(rank) = out+1
                left = first_rank + workers - rank
                need = nearest_count(remaining,int(left,8))
                do while(jumps_left >= left .and. need > 0)
                    associate (b => opbundle(ib))
                        cost = b%nops/b%njumps
                        available = min(b%njumps-offset,jumps_left-(left-1))
                        take = min(available,nearest_count(need,cost))
                        if(take == 0 .and. out >= opbundlestart(rank)) exit
                        take = max(1_8,take)
                        out = out+1
                        ! Until the first cut the original array is already
                        ! in order. Each rank boundary adds at most one piece.
                        if(take /= b%njumps .and. .not.allocated(balanced)) then
                            allocate(balanced(nopbundles+nprocs-1),stat=ierr)
                            if(ierr /= 0)call memerror("distro_opbundles_over_fragments_onebody_ALT")
                            balanced(1:out-1) = opbundle(1:out-1)
                        end if
                        if(allocated(balanced)) then
                            balanced(out) = b
                            if(take /= b%njumps)call slice_bundle(balanced(out),offset,take,cost)
                        end if
                        offset = offset + take
                        if(offset == b%njumps) then
                            offset = 0
                            ib = ib+1
                        end if
                    end associate
                    jumps_left = jumps_left - take
                    remaining = remaining - take*cost
                    need = need - take*cost
                end do
                opbundleend(rank) = out
            end do
            if(ib /= last+1 .or. jumps_left /= 0 .or. remaining /= 0) goto 900
            first_rank = first_rank+nranks
        end do
    end do
    if(ib /= nopbundles+1 .or. first_rank /= nprocs) goto 900
    if(allocated(balanced)) call move_alloc(balanced,opbundle)
    nopbundles = out
    return

900 if(iproc == 0) print *, 'Invalid one-body rank or bundle assignment at pair ',ifrag,ffrag, &
                          ' next bundle ',ib,' first rank ',first_rank
#ifdef _MPI
    call BMPI_ABORT(MPI_COMM_WORLD,101,ierr)
#endif
    stop 101

contains
    ! Round nonnegative work counts without converting to real or adding
    ! half the divisor to a possibly large 64-bit operation count.
    integer(8) function nearest_count(work,unit)
        integer(8), intent(in) :: work,unit
        nearest_count = work/unit
        if(mod(work,unit) >= unit-unit/2)nearest_count = nearest_count+1
    end function nearest_count

    subroutine slice_bundle(b,skip,n,weight)
        type(bund), intent(inout) :: b
        integer(8), intent(in) :: skip,n,weight
        b%njumps = n
        b%nops = n*weight
        if(b%optype == 'P1B')then
            b%pxstart = b%pxstart+skip
            b%pxend = b%pxstart+n-1
        else
            b%nxstart = b%nxstart+skip
            b%nxend = b%nxstart+n-1
            b%nsortstart = b%nxstart
            b%nsortend = b%nxend
        end if
    end subroutine slice_bundle
end subroutine distro_opbundles_over_fragments_onebody_ALT

!========================================================================
!
! routines to create "opbundles" for 1-body density matrices for parallelization
!
!========================================================================
!
! NOTES for 7.3.8  Dec 2014
!  (1) Look at assigned initial, final fragments
!  (2) within each ifrag,ffrag, identify relevant 1-body sector jumps; may need to look at F/R
!  (3) create opbundles for each sector jump; may need to look at F/R
!  (4) assume density matrix goes so fast you don't need to divide up work
!
!  in set1bsectorjumps, hermiticity is not used;
!  it is used, however, in old routine density1b_sector_pjumps and density1b_sector_njumps
!  when skiph=x1bjump(it)%sjmp(spjmp)%diag  is false which happens when in different sectors;
!  I worry this is double counting but it appears not to be
!  it appears opchar = 'h' is not used but need to confirm
!
!  Assumes fragments have already been distributed and assigned
!
!  KSM 21Dec2026: 
!  Both directions are explicit in set1bsectorjumps for these callers.
!  Keep f and h once per ordered pair. Adding b repeats reverse jumps, so we disable.
!  The repeats would impact results with truncation enabled - try it!
!
!  CALLED BY:
!    applicator1b
!    density1b_output 
!    density1b_from_oldwfn
!  
!
   subroutine density_bundles_setup(draft)

   use opbundles
   use fragments
   use verbosity
   use nodeinfo
   use operation_stats
   use io
   implicit none
   integer ifrag,ffrag
   integer nob,nob_draft
   integer(8) :: temptot
   logical draft
   integer ibundle
   integer :: aerr

   nob = 0
   
!   if(nproc > nopbundles)then
!	   draft = .true.
!   else
!      draft = .false.
!   end if
   do ifrag = 1,nfragments
       do ffrag = 1,nfragments
              call count_create_draft_opbundles_den(draft,ifrag,ffrag,.false.,'P1B','f',nob)
              call count_create_draft_opbundles_den(draft,ifrag,ffrag,.false.,'P1B','h',nob)
              call count_create_draft_opbundles_den(draft,ifrag,ffrag,.false.,'N1B','f',nob)
              call count_create_draft_opbundles_den(draft,ifrag,ffrag,.false.,'N1B','h',nob)
           !  KSM 21Dec2026:  Adding b repeats reverse jumps
           !  No affect on results when truncation is off.
	       !if(ifrag <= ffrag)then
           !   call count_create_draft_opbundles_den(draft,ffrag,ifrag,.false.,'P1B','b',nob)
           !   call count_create_draft_opbundles_den(draft,ffrag,ifrag,.false.,'N1B','b',nob)
           !end if
       end do

   end do
   if(iproc==0)then
       print*,' '
       print*,nob,' opbundles needed for density matrices '
       print*,' '
	   if(nprocs > nob*.25 .and. nprocs > 1)then
		   print*,' * * * WARNING * * * '
		   print*,' May have too many MPI ranks to distribute opbundles; could crash '
		   print*,' You can compute wfn only and then use option dx/dxp to generate densities '
		   print*,' * * * WARNING * * * '
		   print*,' '
		   write(logfile,*)' WARNING '
		   write(logfile,*)' May have too many MPI ranks to distribute opbundles '
		   write(logfile,*)' You can compute wfn only and then use option dx/dxp to generate densities '
		   write(logfile,*)' WARNING '
       end if
	   
   end if
   if(draft)then
       if(nob > nopbundles .and. allocated(draft_opbundle))then
           deallocate(draft_opbundle)
           allocate(draft_opbundle(nob), stat=aerr)
           if(aerr /= 0) call memerror("density_bundles_setup 1a")
       end if
       if(.not.allocated(draft_opbundle))then
          allocate(draft_opbundle(nob), stat=aerr)
          if(aerr /= 0) call memerror("density_bundles_setup 2a")
       end if   
   else
      if(nob > nopbundles .and. allocated(opbundle))then
          deallocate(opbundle)
          allocate(opbundle(nob), stat=aerr)
          if(aerr /= 0) call memerror("density_bundles_setup 1b")
      end if
      if(.not.allocated(opbundle))then
         allocate(opbundle(nob), stat=aerr)
         if(aerr /= 0) call memerror("density_bundles_setup b2")
      end if
  end if
   if(.not.allocated(frag_draftopbundlestart)) then
      allocate(frag_draftopbundlestart(nfragments,nfragments), stat=aerr)
      if(aerr /= 0) call memerror("density_bundles_setup 3")
   end if
   nob = 0
    
   do ifrag = 1,nfragments
       do ffrag = 1,nfragments
           frag_draftopbundlestart(ifrag,ffrag) = nob+1

             call count_create_draft_opbundles_den(draft,ifrag,ffrag,.true.,'P1B','f',nob)
             call count_create_draft_opbundles_den(draft,ifrag,ffrag,.true.,'P1B','h',nob)

             call count_create_draft_opbundles_den(draft,ifrag,ffrag,.true.,'N1B','f',nob)
             call count_create_draft_opbundles_den(draft,ifrag,ffrag,.true.,'N1B','h',nob)
!             if(ifrag <= ffrag)then
			 ! KSM 21Dec2026 - Adding b repeats reverse jumps
			 ! no effect with truncation off.
	         !if(ifrag < ffrag)then

             !  call count_create_draft_opbundles_den(draft,ffrag,ifrag,.true.,'P1B','b',nob)
             !  call count_create_draft_opbundles_den(draft,ffrag,ifrag,.true.,'N1B','b',nob)
             !end if
       end do

   end do

   if(.not.allocated(opbundlestart)) then
      allocate( opbundlestart(0:nprocs-1), stat=aerr)
      if(aerr /= 0) call memerror("density_bundles_setup 10")
   end if
   if(.not.allocated(opbundleend)) then
      allocate( opbundleend(0:nprocs-1), stat=aerr)
      if(aerr /= 0) call memerror("density_bundles_setup 20")
   end if
   nopbundles = nob
   
   if(nprocs==1)then  ! default
	   opbundlestart(0)=1
	   opbundleend(0)  = nopbundles
   end if
   call checkbundlefragments
   return

   end subroutine density_bundles_setup

!===============================================================

! creates a draft set of bundles
!
! 
!
subroutine count_create_draft_opbundles_den(draft,ifrag,ffrag,create,optype,hchar,nob)


  use fragments
!  use subsectors
  use sectors
  use opbundles
  use operation_stats
  use jumpNbody
  use jump3body
  use basis
  use nodeinfo

  implicit none

  logical draft
  logical create
  integer nob  !   temporary for # of opbundles
  integer ifrag,ffrag
  character(3) :: optype
  character(1) :: hchar
  integer :: is,fs  ! indices for subsectors
  integer(8) :: xstartx,xendx,ystarty,yendy
  integer :: xsj, ysj, isj
  integer :: cs, ncs, ics
  integer(8) :: cstride
  integer :: ibundle
  logical okay

  type (bund), pointer :: bundle(:)
  type (bund), target :: bundle_dummy(1)
  bundle => bundle_dummy
  if(draft .and. create)bundle => draft_opbundle
  if(.not.draft .and. create)bundle => opbundle

  do is = fragmentlist(ifrag)%ssectorstart, fragmentlist(ifrag)%ssectorend
     do fs = fragmentlist(ffrag)%ssectorstart, fragmentlist(ffrag)%ssectorend

         select case(optype)

!........... ASSIGN PP .......................

         case('P1B')
!........... ASSIGN P .......................

!..........FIND START, STOP FOR P JUMPS..........
!          ASSUME SUBSECTORS SAME AS SECTORS
               xsj = -1
               do isj = 1,x1bjump(1)%nsectjumps
                   if( is == x1bjump(1)%isector(isj) .and.  & 
                        fs == x1bjump(1)%fsector(isj)  ) then
                      xsj = isj
                      exit
                   end if 

               end do

               if(xsj == -1)cycle   ! no P1B operations here
               if(hchar=='h' .and. (is/=fs .or. .not. x1bjump(1)%sjmp(xsj)%diag) )cycle
               if( ( hchar=='f' .or. hchar == 'b') .and.  & 
                   (is==fs .and. x1bjump(1)%sjmp(xsj)%diag) )      cycle
			   if(x1bjump(1)%sjmp(xsj)%njumps<1)cycle
               xstartx = x1bjump(1)%sjmp(xsj)%nstart+1
               xendx   = xstartx + x1bjump(1)%sjmp(xsj)%njumps-1

!..........FIND START, STOP FOR NEUTRON SDs.........
               cs = x1bjump(1)%csjmp(xsj)%cjump(1)  ! this is the first conjugate
                                                     ! neutron sector
               ystarty = xsd(2)%sector(cs)%xsdstart
               ncs = x1bjump(1)%csjmp(xsj)%ncjmps
               cs  = x1bjump(1)%csjmp(xsj)%cjump(ncs)  
               yendy = xsd(2)%sector(cs)%xsdend

!..........CONVERT TO STATE INDICES
               nob = nob+1

               cstride = 1

               if(create)then
                  bundle(nob)%optype     = 'P1B'

                  bundle(nob)%pxstart    = xstartx
                  bundle(nob)%pxend      = xendx
                  bundle(nob)%nxstart    = ystarty
                  bundle(nob)%nxend      = yendy
                  bundle(nob)%cstride    = cstride
                  bundle(nob  )%hchar      = hchar
				  bundle(nob)%njumps     = xendx-xstartx+1
				  bundle(nob)%nops     = (xendx-xstartx+1)*(yendy-ystarty+1)
				  
!............. 'forward'.............

                  if(hchar == 'f')then
                     bundle(nob)%ifragment  = ifrag
                     bundle(nob)%ffragment  = ffrag
                     bundle(nob)%isector = is
                     bundle(nob)%fsector = fs
                  end if

!............. 'backward'.................

                  if(hchar == 'b' .or. hchar == 'h')then
                     bundle(nob)%ifragment  = ffrag
                     bundle(nob)%ffragment  = ifrag
                     bundle(nob)%isector = fs
                     bundle(nob)%fsector = is					 
                  end if
               end if
!........... ASSIGN N .......................

         case('N1B')

!..........FIND START, STOP FOR N JUMPS..........
!          ASSUME SUBSECTORS SAME AS SECTORS
            if(is /= fs)cycle   ! cannot change proton sector

            do xsj = 1,x1bjump(2)%nsectjumps
               
                ncs =  x1bjump(2)%csjmp(xsj)%ncjmps 
                okay = .false.
                do cs = 1,ncs
                  if( is == x1bjump(2)%csjmp(xsj)%cjump(cs)) then
                      okay =.true.
                      ysj = cs
                      exit
                   end if 
                end do
                if(.not.okay)cycle
               if(hchar=='h' .and.  .not. x1bjump(2)%sjmp(xsj)%diag )cycle
               if( ( hchar=='f' .or. hchar == 'b') .and.  & 
                    x1bjump(2)%sjmp(xsj)%diag )      cycle
				if(x1bjump(2)%sjmp(xsj)%njumps<1 )cycle
                xstartx = x1bjump(2)%sjmp(xsj)%nstart+1
                xendx   = xstartx+x1bjump(2)%sjmp(xsj)%njumps -1
!..........FIND START, STOP FOR PROTON SDs.........
!          assume subsectors = sectors!
                ystarty = xsd(1)%sector(is)%xsdstart
                yendy =   xsd(1)%sector(is)%xsdend

!..........CONVERT TO STATE INDICES
                cstride = 1
                nob = nob + 1

                if(create) then  ! set up for N1b operations

                  bundle(nob)%optype     = 'N1B'
                  bundle(nob)%pxstart    = ystarty
                  bundle(nob)%pxend      = yendy
                  bundle(nob)%nxstart    = xstartx
                  bundle(nob)%nxend      = xendx
                  bundle(nob)%nsortstart    = xstartx
                  bundle(nob)%nsortend      = xendx				  
                  bundle(nob)%cstride    = cstride
                  bundle(nob  )%hchar      = hchar
				  bundle(nob)%njumps     = xendx-xstartx+1
				  bundle(nob)%nops     =  (xendx-xstartx+1)*(yendy-ystarty+1)
				  
!............. 'forward'.............

                  if(hchar=='f')then

                     bundle(nob)%ifragment  = ifrag
                     bundle(nob)%ffragment  = ffrag
                     bundle(nob)%isector = is
                     bundle(nob)%fsector = fs
                   end if
!............. 'backward'.................

                  if(hchar=='b' .or. hchar=='h')then

                     bundle(nob)%ifragment  = ffrag
                     bundle(nob)%ffragment  = ifrag
                     bundle(nob)%isector = fs
                     bundle(nob)%fsector = is
                   end if

                end if
            end do
         end select

      end do ! fs
  end do  ! is
  
  return
end subroutine count_create_draft_opbundles_den
!===============================================================
!
! density_bundles_setup emits (initial, final) fragment pairs in ascending
! order. Equal neighbors are one run. Empty pairs need no entries.
subroutine checkbundlefragments
    use fragments, only: nfragments
    use opbundles, only: opbundle, nopbundles
    use nodeinfo, only: iproc
    implicit none
    integer :: ibundle, ifrag, ffrag, prev_i, prev_f

    ! The list is replicated and only rank zero reports diagnostics.
    if(iproc /= 0)return
    prev_i = 0
    prev_f = 0
    do ibundle = 1,nopbundles
        ifrag = opbundle(ibundle)%ifragment
        ffrag = opbundle(ibundle)%ffragment
        ! The first bundle of a run already established bounds and order.
        if(ibundle > 1 .and. ifrag == prev_i .and. ffrag == prev_f)cycle
        if(ifrag < 1 .or. ifrag > nfragments .or. ffrag < 1 .or. ffrag > nfragments)then
            print *, 'Invalid fragment pair at bundle ',ibundle,ifrag,ffrag
            return
        end if
        if(ifrag < prev_i .or. (ifrag == prev_i .and. ffrag < prev_f))then
            print *, 'Out-of-order fragment pairs at bundles ',ibundle-1,ibundle
            print *, 'Previous pair ',prev_i,prev_f,' current pair ',ifrag,ffrag
            return
        end if
        prev_i = ifrag
        prev_f = ffrag
    end do
end subroutine checkbundlefragments


!===============================================================



