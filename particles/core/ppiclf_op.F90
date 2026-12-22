!-----------------------------------------------------------------------
      subroutine ppiclf_gop( x, w, op, n)
      use ppiclf_data
! 
      use particle_globals
      implicit none
! 
      include 'mpif.h'
!
! Input:
!
      real*8 x(n), w(n)
      character*3 op
      integer*4 n
!
! Internal:
!
      integer*4 i, ie
!
      if (op.eq.'+  ') then
      call mpi_allreduce&
     &        (x,w,n,MPI_DOUBLE_PRECISION,mpi_sum,ppiclf_comm,ie)
      elseif (op.EQ.'M  ') then
      call mpi_allreduce&
     &        (x,w,n,MPI_DOUBLE_PRECISION,mpi_max,ppiclf_comm,ie)
      elseif (op.EQ.'m  ') then
      call mpi_allreduce&
     &        (x,w,n,MPI_DOUBLE_PRECISION,mpi_min,ppiclf_comm,ie)
      elseif (op.EQ.'*  ') then
      call mpi_allreduce&
     &        (x,w,n,MPI_DOUBLE_PRECISION,mpi_prod,ppiclf_comm,ie)
      endif

      do i=1,n
         x(i) = w(i)
      enddo

      return
      end
!-----------------------------------------------------------------------
      subroutine ppiclf_igop( x, w, op, n)
      use ppiclf_data
! 
      use particle_globals
      implicit none
! 
      include 'mpif.h'
!
! Input:
!
      integer*4 x(n), w(n)
      character*3 op
      integer*4 n
!
! Internal:
!
      integer*4 i, ierr
!
      if     (op.eq.'+  ') then
        call MPI_Allreduce (x,w,n,mpi_integer,mpi_sum ,ppiclf_comm,ierr)
      elseif (op.EQ.'M  ') then
        call MPI_Allreduce (x,w,n,mpi_integer,mpi_max ,ppiclf_comm,ierr)
      elseif (op.EQ.'m  ') then
        call MPI_Allreduce (x,w,n,mpi_integer,mpi_min ,ppiclf_comm,ierr)
      elseif (op.EQ.'*  ') then
        call MPI_Allreduce (x,w,n,mpi_integer,mpi_prod,ppiclf_comm,ierr)
      endif

      do i=1,n
         x(i) = w(i)
      enddo

      return
      end
!-----------------------------------------------------------------------
      integer*4 function ppiclf_iglsum(a,n)
! 
      implicit none
! 
! Input:
! 
      integer*4 a(1)
      integer*4 n
! 
! Internal:
! 
      integer*4 tsum
      integer*4 tmp(1),work(1)
      integer*4 i
!
      tsum= 0
      do i=1,n
         tsum=tsum+a(i)
      enddo
      tmp(1)=tsum
      call ppiclf_igop(tmp,work,'+  ',1)
      ppiclf_iglsum=tmp(1)
      return
      end
!-----------------------------------------------------------------------
      real*8 function ppiclf_glsum (x,n)
! 
      implicit none
! 
! Vars:
! 
      ! TLJ changed dimension of A
      real*8 x(n),tsum
      real*8 tmp(1),work(1)
      integer*4 i,n
!
      TSUM = 0.0d0
      DO 100 I=1,N
         TSUM = TSUM+X(I)
 100  CONTINUE
      TMP(1)=TSUM
      CALL ppiclf_GOP(TMP,WORK,'+  ',1)
      ppiclf_GLSUM = TMP(1)
      return
      END
!-----------------------------------------------------------------------
      real*8 function ppiclf_glmax(a,n)
! 
      implicit none
! 
! Vars:
! 
      ! TLJ changed dimension of A
      REAL*8 A(n),tmax
      real*8 TMP(1),WORK(1)
      integer*4 i,n
!
      TMAX=-99.0e20
      DO 100 I=1,N
         TMAX=MAX(TMAX,A(I))
  100 CONTINUE
      TMP(1)=TMAX
      CALL ppiclf_GOP(TMP,WORK,'M  ',1)
      ppiclf_GLMAX=TMP(1)
      return
      END
!-----------------------------------------------------------------------
      integer*4 function ppiclf_iglmax(a,n)
! 
      implicit none
! 
! Vars:
! 
      ! TLJ changed dimension of A
      integer*4 a(n),tmax
      integer*4 tmp(1),work(1)
      integer*4 i,n
!
      tmax= -999999999
      do i=1,n
         tmax=max(tmax,a(i))
      enddo
      tmp(1)=tmax
      call ppiclf_igop(tmp,work,'M  ',1)
      ppiclf_iglmax=tmp(1)
      return
      end
!-----------------------------------------------------------------------
      real*8 function ppiclf_glmin(a,n)
! 
      implicit none
! 
! Vars:
! 
      ! TLJ changed dimension of A
      REAL*8 A(n),tmin
      real*8 TMP(1),WORK(1)
      integer*4 i,n
!
      TMIN=99.0e20
      DO 100 I=1,N
         TMIN=MIN(TMIN,A(I))
  100 CONTINUE
      TMP(1)=TMIN
      CALL ppiclf_GOP(TMP,WORK,'m  ',1)
      ppiclf_GLMIN = TMP(1)
      return
      END
!-----------------------------------------------------------------------
      integer*4 function ppiclf_iglmin(a,n)
! 
      implicit none
! 
! Vars:
! 
      ! TLJ changed dimension of a
      integer*4 a(n),tmin
      integer*4 tmp(1),work(1)
      integer*4 i, n
!
      tmin=  999999999
      do i=1,n
         tmin=min(tmin,a(i))
      enddo
      tmp(1)=tmin
      call ppiclf_igop(tmp,work,'m  ',1)
      ppiclf_iglmin=tmp(1)
      return
      end
!-----------------------------------------------------------------------
      real*8 function ppiclf_vlmin(vec,n)
! 
      implicit none
! 
! Vars:
! 
      ! TLJ changed dimension of VEC
      REAL*8 VEC(n),tmin
      integer*4 i, n
!
      TMIN = 99.0E20
      DO 100 I=1,N
         TMIN = MIN(TMIN,VEC(I))
 100  CONTINUE
      ppiclf_VLMIN = TMIN
      return
      END
!-----------------------------------------------------------------------
      real*8 function ppiclf_vlmax(vec,n)
! 
      implicit none
! 
! Vars:
! 
      ! TLJ changed dimension of VEC
      REAL*8 VEC(n),tmax
      integer*4 i, n
!
      TMAX =-99.0E20
      do i=1,n
         TMAX = MAX(TMAX,VEC(I))
      enddo
      ppiclf_VLMAX = TMAX
      return
      END
!-----------------------------------------------------------------------
      subroutine ppiclf_copy(a,b,n)
! 
      implicit none
! 
! Vars:
! 
      ! TLJ changed dimension of A and B
      real*8 a(n),b(n)
      integer*4 i,n
!

      do i=1,n
         a(i)=b(i)
      enddo

      return
      end
!-----------------------------------------------------------------------
      subroutine ppiclf_icopy(a,b,n)
! 
      implicit none
! 
! Vars:
! 
      ! TLJ changed dimension of A and B
      INTEGER*4 A(n), B(n)
      integer*4 i,n
!
      DO 100 I = 1, N
 100     A(I) = B(I)
      return
      END
!-----------------------------------------------------------------------
      subroutine ppiclf_chcopy(a,b,n)
! 
      implicit none
! 
! Vars:
! 
      ! TLJ changed A and B dimenions
      CHARACTER*1 A(n), B(n)
      integer*4 i,n
!
      DO 100 I = 1, N
 100     A(I) = B(I)
      return
      END
!-----------------------------------------------------------------------
      subroutine ppiclf_exittr(stringi,rdata,idata)
      use ppiclf_data
! 
      use particle_globals
      implicit none
! 
      include 'mpif.h'
! 
! Vars:
! 
      character*(*) stringi
      integer*4 ilen, ierr, idata
      real*8 rdata
!
      ! Message ends at an optional '$' terminator, else at its length
      ilen = INDEX(stringi,'$') - 1
      if (ilen .lt. 0) ilen = LEN_TRIM(stringi)

      ! Print from the calling rank: errors are often raised on one rank
      write(6,1) ppiclf_nid, stringi(1:ilen), rdata, idata
    1 format('PPICLF: ERROR (rank ',i6,') ',a,1x,1p1e14.6,i10)
      flush(6)

!     call mpi_finalize (ierr)
      call mpi_abort(ppiclf_comm, 1, ierr)

      return
      end
!-----------------------------------------------------------------------
      subroutine ppiclf_printsri(stringi,rdata,idata)
      use ppiclf_data
! 
      use particle_globals
      implicit none
! 
      include 'mpif.h'
!
! Vars:
!

      character*(*) stringi
      integer*4 ilen, idata, ierr
      real*8 rdata
      ! Message ends at an optional '$' terminator, else at its length
      ilen = INDEX(stringi,'$') - 1
      if (ilen .lt. 0) ilen = LEN_TRIM(stringi)

      call mpi_barrier(ppiclf_comm,ierr)

      if (ppiclf_nid.eq.0 .and. ppiclf_verbose.gt.0)&
     &   write(6,1) stringi(1:ilen), rdata, idata
    1 format('PPICLF: ',a,1x,1p1e14.6,i10)

      call mpi_barrier(ppiclf_comm,ierr)

      return
      end
!-----------------------------------------------------------------------
      subroutine ppiclf_printsi(stringi,idata)
      use ppiclf_data
! 
      use particle_globals
      implicit none
! 
      include 'mpif.h'
!
! Vars:
!
      character*(*) stringi
      integer*4 ilen, idata, ierr
!
      ! Message ends at an optional '$' terminator, else at its length
      ilen = INDEX(stringi,'$') - 1
      if (ilen .lt. 0) ilen = LEN_TRIM(stringi)

      call mpi_barrier(ppiclf_comm,ierr)

      if (ppiclf_nid.eq.0 .and. ppiclf_verbose.gt.0)&
     &   write(6,1) stringi(1:ilen), idata
    1 format('PPICLF: ',a,1x,i9)

      call mpi_barrier(ppiclf_comm,ierr)

      return
      end
!-----------------------------------------------------------------------
      subroutine ppiclf_printsr(stringi,rdata)
      use ppiclf_data
! 
      use particle_globals
      implicit none
! 
      include 'mpif.h'
!
! Vars:
!
      character*(*) stringi
      integer*4 ilen, ierr
      real*8 rdata
!
      ! Message ends at an optional '$' terminator, else at its length
      ilen = INDEX(stringi,'$') - 1
      if (ilen .lt. 0) ilen = LEN_TRIM(stringi)

      call mpi_barrier(ppiclf_comm,ierr)

      if (ppiclf_nid.eq.0 .and. ppiclf_verbose.gt.0)&
     &   write(6,1) stringi(1:ilen), rdata
    1 format('PPICLF: ',a,1x,1p1e14.6)

      call mpi_barrier(ppiclf_comm,ierr)

      return
      end
!-----------------------------------------------------------------------
      subroutine ppiclf_prints(stringi)
      use ppiclf_data
! 
      use particle_globals
      implicit none
! 
      include 'mpif.h'
!
! Vars:
!
      character*(*) stringi
      integer*4 ilen, ierr
!
      ! Message ends at an optional '$' terminator, else at its length
      ilen = INDEX(stringi,'$') - 1
      if (ilen .lt. 0) ilen = LEN_TRIM(stringi)

      call mpi_barrier(ppiclf_comm,ierr)

      if (ppiclf_nid.eq.0 .and. ppiclf_verbose.gt.0)&
     &   write(6,1) stringi(1:ilen)
    1 format('PPICLF: ',a)

      call mpi_barrier(ppiclf_comm,ierr)

      return
      end
!-----------------------------------------------------------------------
      SUBROUTINE PPICLF_BLANK(A,N)
! 
      implicit none
! 
! Vars:
!
      ! TLJ changed dimension of A
      CHARACTER*1 A(N)
      CHARACTER*1 BLNK
      SAVE        BLNK
      DATA        BLNK /' '/
      integer*4 i,n
!
!
      DO 10 I=1,N
         A(I)=BLNK
   10 CONTINUE
      RETURN
      END
!-----------------------------------------------------------------------
      INTEGER*4 FUNCTION PPICLF_INDX1(S1,S2)
! 
      implicit none
! 
! Vars:
!
      CHARACTER*1 S1(132),S2
      integer*4 n1, i
!
      N1=132
      PPICLF_INDX1=0
      IF (N1.LT.1) return
!
      DO 100 I=1,N1
         IF (S1(I).EQ.S2) THEN
            PPICLF_INDX1=I
            return
         ENDIF
  100 CONTINUE
!
      return
      END
!-----------------------------------------------------------------------
      character*132 FUNCTION PPICLF_CHSTR(S1,indx1)
! 
      implicit none
! 
! Vars:
!
      ! TLJ modified, but not sure why I had to
      CHARACTER S1
      INTEGER indx1
!
      PPICLF_CHSTR = S1(1:indx1)
      return
      END
!-----------------------------------------------------------------------
      subroutine ppiclf_byte_open_mpi(fnamei,mpi_fh,ifro,ierr)
      use ppiclf_data
! 
      use particle_globals
      implicit none
! 
      include 'mpif.h'
!
! Vars:
!
      character fnamei*(*)
      logical ifro
      CHARACTER*1 BLNK
      DATA BLNK/' '/
      character*132 fname
      character*1   fname1(132)
      equivalence  (fname1,fname)
      integer*4 imode, ierr, mpi_fh
!
      imode = MPI_MODE_WRONLY+MPI_MODE_CREATE
      if(ifro) then
        imode = MPI_MODE_RDONLY 
      endif

      call MPI_file_open(ppiclf_comm,fnamei,imode,&
     &                   MPI_INFO_NULL,mpi_fh,ierr)

      return
      end
!--------------------------------------------------------------------------
      subroutine ppiclf_byte_read_mpi(buf,icount,mpi_fh,ierr)
      use ppiclf_data
! 
      use particle_globals
      implicit none
! 
      include 'mpif.h'
!
! Vars:
!
      real*4 buf(1)          ! buffer
      integer*4 iout, icount, mpi_fh, ierr
!

      iout = icount ! icount is in 4-byte words
      call MPI_file_read_all(mpi_fh,buf,iout,MPI_REAL,&
     &                       MPI_STATUS_IGNORE,ierr)

      return
      end
!--------------------------------------------------------------------------
      subroutine ppiclf_byte_write_mpi(buf,icount,iorank,mpi_fh,ierr)
      use ppiclf_data
! 
      use particle_globals
      implicit none
! 
      include 'mpif.h'
!
! Vars:
!
      real*4 buf(1)          ! buffer
      integer*4 icount, iorank, mpi_fh, ierr, iout
!

      iout = icount ! icount is in 4-byte words
      if(iorank.ge.0 .and. ppiclf_nid.ne.iorank) iout = 0
      call MPI_file_write_all(mpi_fh,buf,iout,MPI_REAL,&
     &                        MPI_STATUS_IGNORE,ierr)

      return
      end
!--------------------------------------------------------------------------
      subroutine ppiclf_byte_close_mpi(mpi_fh,ierr)
! 
      implicit none
! 
      include 'mpif.h'
!
! Vars:
!
      integer*4 mpi_fh, ierr
!

      call MPI_file_close(mpi_fh,ierr)

      return
      end
!--------------------------------------------------------------------------
      subroutine ppiclf_byte_set_view(ioff_in,mpi_fh)
! 
      implicit none
! 
      include 'mpif.h'
!
! Vars:
!
      integer*8 ioff_in
      integer*4 mpi_fh, ierr
!
      call MPI_file_set_view(mpi_fh,ioff_in,MPI_BYTE,MPI_BYTE,&
     &                       'native',MPI_INFO_NULL,ierr)

      return
      end
!--------------------------------------------------------------------------
      subroutine ppiclf_bcast(buf,len)
      use ppiclf_data
! 
      use particle_globals
      implicit none
! 
      include 'mpif.h'
!
! Vars:
!
      real*4 buf(1)
      integer*4 len, ierr
!

      call mpi_bcast (buf,len,mpi_byte,0,ppiclf_comm,ierr)

      return
      end
!--------------------------------------------------------------------------
!-----------------------------------------------------------------------
! Uniform random numbers from a particle's own stream: splitmix32, as
! MFC's s_prng_splitmix32 (hashed Weyl sequence: different seeds give
! unrelated streams). state: the generator state, kept in the particle's
! rprop slot PPICLF_R_SEED (an integer below 2**32, exact in a double);
! advanced by n draws. u(1:n) in (0,1): 0 becomes the smallest positive
! double, so log(u) in the Box-Muller transforms stays finite.
      subroutine ppiclf_op_UniformRandom(state,u,n)
!
      implicit none
!
      integer*4 n
      real*8 state, u(n)
!
      integer*4 k
      integer*8 s, z, ppiclf_op_MulMod32
      external ppiclf_op_MulMod32
!
      s = nint(state,8)
      do k = 1,n
         s = iand(s + 2654435769_8, 4294967295_8)
         z = ppiclf_op_MulMod32(ieor(s,ishft(s,-16)), 2246822507_8)
         z = ppiclf_op_MulMod32(ieor(z,ishft(z,-13)), 3266489909_8)
         z = ieor(z,ishft(z,-16))
         u(k) = max(dble(z)/4294967296.0d0, tiny(1.0d0))
      enddo
      state = dble(s)
!
      return
      end
!-----------------------------------------------------------------------
! a*b mod 2**32 for a, b in [0, 2**32); b is split into 16-bit halves so
! no intermediate product exceeds 2**49 (MFC's f_mulmod32)
      integer*8 function ppiclf_op_MulMod32(a,b)
!
      implicit none
!
      integer*8 a, b
!
      ppiclf_op_MulMod32 = iand(a*iand(b,65535_8)&
     &   + iand(a*ishft(b,-16),65535_8)*65536_8, 4294967295_8)
!
      return
      end
