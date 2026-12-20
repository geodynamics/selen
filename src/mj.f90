!
!
!   
   INTEGER FUNCTION MJ (J)
   IMPLICIT NONE 
   INTEGER J, L
!
! Given the harmonic index j=l(l+1)/2+m+1, returns m (order) 
! -GS 10.09.07 
!
 If(j<0) then 
	  Write(88,*) "MJ: The J-index is out of bounds" 
 	  Write(88,*) "The program will STOP ----------"
 	  Write(*, *) "MJ: The J-index is out of bounds"  
 	  Write(*, *) "The program will STOP ----------"	   
          call stop_config 
	  Stop
 endif
!
! estimate l from the square root then use corrective loops
   l=int((sqrt(max(8.d0*dble(j)-7.d0,1.d0))-1.d0)/2.d0)
   do while (l>0 .and. l*(l+1)/2+1>j)
      l=l-1
   enddo
   do while ((l+1)*(l+2)/2+1<=j)
      l=l+1
   enddo
   mj=j-1-l*(l+1)/2
   return 
   end FUNCTION MJ 
!
!
!
