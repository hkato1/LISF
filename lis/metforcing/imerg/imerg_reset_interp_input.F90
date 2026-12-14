!-----------------------BEGIN NOTICE -- DO NOT EDIT-----------------------
! NASA Goddard Space Flight Center
! Land Information System Framework (LISF)
! Version 7.8
!
! Copyright (c) 2026 United States Government as represented by the
! Administrator of the National Aeronautics and Space Administration.
! All Rights Reserved.
!-------------------------END NOTICE -- DO NOT EDIT-----------------------
!BOP
!
! !ROUTINE: imerg_reset_interp_input
!  \label{imerg_reset_interp_input}
!
! !REVISION HISTORY:
!  01 Feb 2016: James Geiger: Initial specification
!
! !INTERFACE:
subroutine imerg_reset_interp_input(n, findex, gridDesci)
! !USES:

   use LIS_coreMod,        only : LIS_rc, LIS_isatAfinerResolution
   use LIS_logMod,         only : LIS_logunit, LIS_endrun
   use imerg_forcingMod,    only : imerg_struc

   implicit none
! !ARGUMENTS: 
   integer, intent(in) :: n
   integer, intent(in) :: findex
   real, intent(in)    :: gridDesci(50)

! !DESCRIPTION:
! Resets the neighbours and weights arrays used for spatially
! interpolating the IMERG forcing data to the LIS running domain.
!
!  The arguments are: 
!  \begin{description}
!  \item[n]
!    index of the nest
!  \item[findex]
!    forcing index
!  \item[gridDesci]
!    array of magic numbers describing the IMERG forcing domain
!  \end{description}
!
!  The routines invoked are: 
!  \begin{description}
!   \item[bilinear\_interp\_input](\ref{bilinear_interp_input}) \newline
!    computes the neighbor, weights for bilinear interpolation
!   \item[conserv\_interp\_input](\ref{conserv_interp_input}) \newline
!    computes the neighbor, weights for conservative interpolation
!   \item[upscaleByAveraging\_input](\ref{upscaleByAveraging_input}) \newline
!    computes the neighbors for upscaling by averaging
!   \item[LIS\_isatAfinerResolution](\ref{LIS_isatAfinerResolution}) \newline
!    determines whether LIS' running domain is at a finer resolution
!    than the given resolution
!  \end{description}
!EOP

   integer :: rc

   deallocate(imerg_struc(n)%n111, stat=rc)
   deallocate(imerg_struc(n)%n112, stat=rc)
   deallocate(imerg_struc(n)%n122, stat=rc)
   deallocate(imerg_struc(n)%n212, stat=rc)
   deallocate(imerg_struc(n)%n222, stat=rc)
   deallocate(imerg_struc(n)%w112, stat=rc)
   deallocate(imerg_struc(n)%w122, stat=rc)
   deallocate(imerg_struc(n)%w212, stat=rc)
   deallocate(imerg_struc(n)%w222, stat=rc)

   if ( LIS_isatAfinerResolution(n,gridDesci(9)) ) then

      imerg_struc(n)%met_interp = LIS_rc%met_interp(findex)

      write(LIS_logunit,*) 'MSG: The IMERG forcing resolution is coarser ' // &
                           'than the running domain.'
      write(LIS_logunit,*) '     Interpolating with the ' // &
                           trim(imerg_struc(n)%met_interp) // ' method.'

      if ( imerg_struc(n)%met_interp == "budget-bilinear" ) then

         allocate(imerg_struc(n)%n112(LIS_rc%lnc(n)*LIS_rc%lnr(n),25))
         allocate(imerg_struc(n)%n122(LIS_rc%lnc(n)*LIS_rc%lnr(n),25))
         allocate(imerg_struc(n)%n212(LIS_rc%lnc(n)*LIS_rc%lnr(n),25))
         allocate(imerg_struc(n)%n222(LIS_rc%lnc(n)*LIS_rc%lnr(n),25))
         allocate(imerg_struc(n)%w112(LIS_rc%lnc(n)*LIS_rc%lnr(n),25))
         allocate(imerg_struc(n)%w122(LIS_rc%lnc(n)*LIS_rc%lnr(n),25))
         allocate(imerg_struc(n)%w212(LIS_rc%lnc(n)*LIS_rc%lnr(n),25))
         allocate(imerg_struc(n)%w222(LIS_rc%lnc(n)*LIS_rc%lnr(n),25))

         call conserv_interp_input(n,gridDesci,         &
                 imerg_struc(n)%n112,imerg_struc(n)%n122, &
                 imerg_struc(n)%n212,imerg_struc(n)%n222, &
                 imerg_struc(n)%w112,imerg_struc(n)%w122, &
                 imerg_struc(n)%w212,imerg_struc(n)%w222)
      endif
   else
      imerg_struc(n)%met_interp = LIS_rc%met_upscale(findex)

      write(LIS_logunit,*) 'MSG: The IMERG forcing resolution is finer ' // &
                           'than the running domain.'
      write(LIS_logunit,*) '     Upscaling with the ' // &
                           trim(imerg_struc(n)%met_interp) // ' method.'
   
   
      select case( imerg_struc(n)%met_interp )
      case( "average" )
         allocate(imerg_struc(n)%n111(imerg_struc(n)%mi))
   
         call upscaleByAveraging_input(gridDesci,                   &
                                       LIS_rc%gridDesc(n,:),        &
                                       imerg_struc(n)%mi,            &
                                       LIS_rc%lnc(n)*LIS_rc%lnr(n), &
                                       imerg_struc(n)%n111)

      case default
         write(LIS_logunit,*) 'The specified spatial interpolation option '
         write(LIS_logunit,*) 'is not supported for IMERG.'
         write(LIS_logunit,*) 'LIS is stopping.'
         call LIS_endrun()
      end select
   endif

end subroutine imerg_reset_interp_input
