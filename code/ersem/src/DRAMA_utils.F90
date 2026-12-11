! Shared DRAMA response functions for ERSEM producer and consumer models.
! See Flynn and Mitra, DRAMA v4, sections 2.5, 3.1 and 3.4:
! https://zenodo.org/records/13354425/files/DRAMAzen4.pdf
module ersem_drama_utils
   use fabm_types
   use ersem_shared

   implicit none

   public
   
contains

   ! Bell-shaped environmental response: health modifies the operating
   ! limits around Xopt; XH and XK shape the two normalized response curves.
   function get_sigmoidal(X, Hlth, Xopt,XCuH, Xmin, Xmax, XH, XK) result(Xreg)
      real(rk), intent(in)::        Hlth,XCuH, XH, XK, Xmax, Xmin, Xopt 
      real(rk), intent(in)::        X
      real(rk) :: Xreg
      real(rk) :: Xminop, Xmaxop, rXmin, rXmax, cXmin, cXmax

           !minimum operation S affected by cell health (%o    )
      Xminop = Xopt-(Hlth+0.05_rk)**XCuH*(Xopt-Xmin)
        
      !relative S-growth curve at lower S (dl)
      rXmin = 0._rk
      IF (X>Xminop .AND. X<=Xopt) then 
          rXmin = (X-Xminop)/(Xopt-Xminop)
      ELSEIF (X>Xopt) then 
          rXmin = 1._rk
      ENDIF
      
      !curve shape for minimum S-growth relationship (dl)
      cXmin = (1._rk+XK**XH)*(rXmin**XH)/(rXmin**XH+XK**XH)

      !maximum operation S affected by cell health (%o)
      Xmaxop = Xopt+(Hlth+0.05_rk)**XCuH*(Xmax-Xopt)
      
      !relative S-growth curve at higher S (dl)
      rXmax = 0._rk
      IF (X<Xmaxop .AND. X>=Xopt) then
          rXmax =  (Xmaxop-X)/(Xmaxop-Xopt)
      ELSEIF (X<Xopt) then
              rXmax =  1._rk
      end if
      
      !curve shape for maximum S-growth relationship (dl)
      cXmax = (1._rk+XK**XH)*(rXmax**XH)/(rXmax**XH+XK**XH) 
      
      !quotient for the impact of S upon growth (dl)
      Xreg = max(0._rk,cXmin)*cXmax
       !write(*,*) 'X,Xreg, Xminop, rXmin,cXmin,Xmaxop,rXmax,cXmax',X,Xreg, Xminop, rXmin,cXmin,Xmaxop,rXmax,cXmax

   end function

   function get_treg(TK, Tlow, TKopt, Ea, EH, EL, Bk) result(Treg)
    real(rk), intent(in):: TK, Tlow, TKopt, Ea, EH, EL, Bk
    real(rk) :: Treg, ATK,  TKL 
            ! DRAMA temperature regulation
                    ! convert to Kelvin
        !TK = ETW + 273.15_rk
        TKL = Tlow + 273.15_rk
        !TKopt = Topt + 273.15_rk

        !ATK   Correction, normalisation, factor to ensure that RK return 1 when T is Topt
        ATK = 1._rk/(EXP(-Ea/(Bk*TKopt))/(1._rk+Ea/(EH-Ea)*(1._rk+EXP((EL/Bk)*(1._rk/TKL-1._rk/TKopt)))))
        
        ! quotient for the impact of T upon growth; gives a scalar for maximum growth rate relative to the maximum achived at Topt (dl)
        Treg = ATK*EXP(-Ea/(Bk*TK))/(1._rk+Ea/(EH-Ea)*(EXP((EH/Bk)*(1._rk/TKopt-1._rk/TK))+EXP((EL/Bk)*(1._rk/TKL-1._rk/TK))))
    end function
    ! N acquisition controls shared by nitrate and ammonium: Qt adjusts the
    ! substrate half-saturation (Af, AfT), while Qv and MCcon modulate the
    ! acquisition potential AP. P status changes the operational N quotas.
    subroutine get_uptakeNut(UmT, RelUm, NCopt,NCo,PCoNCopt,NC, PCu, NCu, KiN, HiN,Kt,Kto, TCup, PCoNCm, NCm, KdN,HdN, MCcon ,Af,AfT,AP,Qt,Qv)
        real(rk), intent(in):: UmT, RelUm, NCopt,NCo, PCoNCopt,NC, PCu, NCu, KiN, HiN,Kt,Kto, TCup, PCoNCm, NCm, KdN,HdN, MCcon 
        real(rk), intent(out):: Af,AfT,AP,Qt,Qv
        real(rk) :: trans, NCPopt, CPm, APopt, NCPm
        
        !resource uptake  
        !acquisition potential for resource at NC=NCopt to match Umax (gN gC-1 d-1)  
        APopt = (UmT*RelUm)*NCopt
        
        IF (PCu<NCu)then
            trans= PCu
        else
            trans = 1._rk
        endif
        
        !optimum N:C controlling resource transport, affected by PC status (gN gC)-1
        NCPopt = PCoNCopt+trans*(NCopt-PCoNCopt)
        
        !relative value of quota between optimum and minimum; used to control (de)repression of affinity between the default Kt value and maximum (i.e. minimum operational Kt) (dl)
        Qt =  0._rk
        IF(NC<NCPopt)   Qt = MIN(1._rk,(NCPopt-NC)/(NCPopt-NCo))
        
        ! substrate affinity, increases as Q decreases below Qopt (mgN m-3 )
        ! DRAMA (1-(1+KiN^HiN)*Qt^HiN/(Qt^HiN+KiN^HiN))*(Kt-Kto)+Kto - original DRAMA
        Af = (1._rk-(1._rk+KiN**HiN)*Qt**HiN/(Qt**HiN+KiN**HiN))*(Kt-Kto)+Kto
    
        
        !T-corrected substrate affinity (mgN m-3  )
        AfT = Af * TCup
        
        !maximum N:C controlling resource transport, affected by PC status (gN gC-1)
        !CPm = PCoNCm+IF((PCu<NCu),PCu,1)*(NO3Cm-PCoNCm) - original DRAMA
        NCPm = PCoNCm + trans*(NCm-PCoNCm) 
        
        !relative value of quota between optimum and maximum; used to control (de)repression of uptake (i.e. modulated transport) between 0 and maximum (dl)    
        Qv = 1._rk
        IF(NC>NCPopt)  Qv= (NCPm-NC)/(NCPm-NCPopt)
                
        Qv= max(Qv ,0._rk)
        
         !Qv = MAX(IF(NC>NCPopt,(NCPm-NC)/(NCPm-NCPopt),1),0)   - orginial DRAMA 

        ! acqusiton potential for resource (gN gC-1 d-1)
        AP = (1._rk+KdN**HdN)*Qv**HdN/(Qv**HdN+KdN**HdN)*APopt*MCcon
        
        !   IF(NC>NCPm) then ! RJT swapped NCPm for NCPopt, and < instead of >
        !     AP = (1._rk+self%KdN**self%HdN)*Qv**self%HdN/(Qv**self%HdN+self%KdN**self%HdN)*APopt
        !     !    AP_p = (1._rk+self%KdN**self%HdN)*Qv**self%HdN/(Qv**self%HdN+self%KdN**self%HdN)
        !     else
        !     !    AP_p = 1._rk    ! 0 instead of 1 RJT
        !        AP = 0._rk    ! 0 instead of 1 RJT
        !   end if
                                       
        !   AP= AP_p*APopt
        !  !acqusiton potential for NH4 (gN gC-1 d-1)
        !   IF(NC<NH4CPm) then !less than instead of more? RJT
        !     APNH4 =((1._rk+self%KdN**self%HdN)*NH4Qv**self%HdN/(NH4Qv**self%HdN+self%KdN**self%HdN))* APoptNH4
        !  else
        !     APNH4 = 0._rk ! Zero not 1 in DRAMA excell
        !  endif
    end subroutine
    


end module