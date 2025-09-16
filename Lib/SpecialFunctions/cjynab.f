

      subroutine cjyna ( n, z, nm, cbj, cdj, cby, cdy )

c*********************************************************************72
c
cc CJYNA: Bessel functions and derivatives, Jn(z) and Yn(z) of complex argument.
c
c  Licensing:
c
c    This routine is copyrighted by Shanjie Zhang and Jianming Jin.  However, 
c    they give permission to incorporate this routine into a user program 
c    provided that the copyright is acknowledged.
c
c  Modified:
c
c    02 August 2012
c
c  Author:
c
c    Shanjie Zhang, Jianming Jin
c
c  Reference:
c
c    Shanjie Zhang, Jianming Jin,
c    Computation of Special Functions,
c    Wiley, 1996,
c    ISBN: 0-471-11963-6,
c    LC: QA351.C45.
c
c  Parameters:
c
c    Input, integer N, the order of Jn(z) and Yn(z).
c
c    Input, complex*16 Z, the argument of Jn(z) and Yn(z).
c
c    Output, integer NM, the highest order computed.
c
c    Output, complex*16, CBJ(0:N), CDJ(0:N), CBY(0:N), CDY(0:N),
c    the values of Jn(z), Jn'(z), Yn(z), Yn'(z).
c
      implicit none

      integer n

      double precision a0
      complex*16 cbj(0:n)
      complex*16 cbj0
      complex*16 cbj1
      complex*16 cby(0:n)
      complex*16 cby0
      complex*16 cby1
      complex*16 cdj(0:n)
      complex*16 cdj0
      complex*16 cdj1
      complex*16 cdy(0:n)
      complex*16 cdy0
      complex*16 cdy1
      complex*16 cf
      complex*16 cf1
      complex*16 cf2
      complex*16 cg0
      complex*16 cg1
      complex*16 ch0
      complex*16 ch1
      complex*16 ch2
      complex*16 cj0
      complex*16 cj1
      complex*16 cjk
      complex*16 cp11
      complex*16 cp12
      complex*16 cp21
      complex*16 cp22
      complex*16 cs
      complex*16 cyk
      complex*16 cyl1
      complex*16 cyl2
      complex*16 cylk
      integer k
      integer lb
      integer lb0
      integer m
      integer msta1
      integer msta2
      integer nm
      double precision pi
      double precision wa
      double precision ya0
      double precision ya1
      double precision yak
      complex*16 z

      pi = 3.141592653589793D+00
      a0 = cdabs ( z )
      nm = n

      if ( a0 .lt. 1.0D-100 ) then
        do k = 0, n
          cbj(k) = cmplx ( 0.0D+00, 0.0D+00 )
          cdj(k) = cmplx ( 0.0D+00, 0.0D+00 )
          cby(k) = - cmplx ( 1.0D+30, 0.0D+00 )
          cdy(k) = cmplx ( 1.0D+30, 0.0D+00 )
        end do
        cbj(0) = cmplx ( 1.0D+00, 0.0D+00 )
        cdj(1) = cmplx ( 0.5D+00, 0.0D+00 )
        return
      end if

      call cjy01 ( z, cbj0, cdj0, cbj1, cdj1, cby0, cdy0, cby1, cdy1 )
      cbj(0) = cbj0
      cbj(1) = cbj1
      cby(0) = cby0
      cby(1) = cby1
      cdj(0) = cdj0
      cdj(1) = cdj1
      cdy(0) = cdy0
      cdy(1) = cdy1

      if ( n .le. 1 ) then
        return
      end if

      if ( n .lt. int ( 0.25D+00 * a0 ) ) then

        cj0 = cbj0
        cj1 = cbj1
        do k = 2, n
          cjk = 2.0D+00 * ( k - 1.0D+00 ) / z * cj1 - cj0
          cbj(k) = cjk
          cj0 = cj1
          cj1 = cjk
        end do

      else

        m = msta1 ( a0, 200 )

        if ( m .lt. n ) then
          nm = m
        else
          m = msta2 ( a0, n, 15 )
        end if

        cf2 = cmplx ( 0.0D+00, 0.0D+00 ) 
        cf1 = cmplx ( 1.0D-30, 0.0D+00 )
        do k = m, 0, -1
          cf = 2.0D+00 * ( k + 1.0D+00 ) / z * cf1 - cf2
          if ( k .le. nm ) then
            cbj(k) = cf
          end if
          cf2 = cf1
          cf1 = cf
        end do

        if ( cdabs ( cbj1 ) .lt. cdabs ( cbj0 ) ) then
          cs = cbj0 / cf
        else
          cs = cbj1 / cf2
        end if

        do k = 0, nm
          cbj(k) = cs * cbj(k)
        end do

      end if

      do k = 2, nm
        cdj(k) = cbj(k-1) - k / z * cbj(k)
      end do
      ya0 = cdabs ( cby0 )
      lb = 0
      cg0 = cby0
      cg1 = cby1
      do k = 2, nm
        cyk = 2.0D+00 * ( k - 1.0D+00 ) / z * cg1 - cg0
        if ( cdabs ( cyk ) .le. 1.0D+290 ) then         
          yak = cdabs ( cyk )
          ya1 = cdabs ( cg0 )
          if ( yak .lt. ya0 .and. yak .lt. ya1 ) then
            lb = k
          end if
          cby(k) = cyk
          cg0 = cg1
          cg1 = cyk
        end if
      end do

      if ( lb .le. 4 .or. dimag ( z ) .eq. 0.0D+00 ) then
        go to 20
      end if

10    continue

      if (lb .eq. lb0) then
        go to 20
      end if

      ch2 = cmplx ( 1.0D+00, 0.0D+00 )
      ch1 = cmplx ( 0.0D+00, 0.0D+00 )
      lb0 = lb
      do k = lb, 1, -1
        ch0 = 2.0D+00 * k / z * ch1 - ch2
        ch2 = ch1
        ch1 = ch0
      end do
      cp12 = ch0
      cp22 = ch2
      ch2 = cmplx ( 0.0D+00, 0.0D+00 )
      ch1 = cmplx ( 1.0D+00, 0.0D+00 )
      do k = lb, 1, -1
        ch0 = 2.0D+00 * k / z * ch1 - ch2
        ch2 = ch1
        ch1 = ch0
      end do
      cp11 = ch0
      cp21 = ch2

      if ( lb .eq. nm ) then
        cbj(lb+1) = 2.0D+00 * lb / z * cbj(lb) - cbj(lb-1)
      end if

      if ( cdabs ( cbj(1) ) .lt. cdabs ( cbj(0) ) ) then
        cby(lb+1) = ( cbj(lb+1) * cby0 - 2.0D+00 * cp11 
     &    / ( pi * z ) ) / cbj(0)
        cby(lb) = ( cbj(lb) * cby0 + 2.0D+00 * cp12 / ( pi * z ) ) 
     &    / cbj(0)
      else
        cby(lb+1) = ( cbj(lb+1) * cby1 - 2.0D+00 * cp21 
     &    / ( pi * z ) ) / cbj(1)
        cby(lb) = ( cbj(lb) * cby1 + 2.0D+00 * cp22 / ( pi * z ) ) 
     &    / cbj(1)
      end if

      cyl2 = cby(lb+1)
      cyl1 = cby(lb)
      do k = lb - 1, 0, -1
        cylk = 2.0D+00 * ( k + 1.0D+00 ) / z * cyl1 - cyl2
        cby(k) = cylk
        cyl2 = cyl1
        cyl1 = cylk
      end do

      cyl1 = cby(lb)
      cyl2 = cby(lb+1)
      do k = lb + 1, nm - 1
        cylk = 2.0D+00 * k / z * cyl2 - cyl1
        cby(k+1) = cylk
        cyl1 = cyl2
        cyl2 = cylk
      end do

      do k = 2, nm
        wa = cdabs ( cby(k) )
        if ( wa .lt. cdabs ( cby(k-1) ) ) then
          lb = k
        end if
      end do

      go to 10

20    continue

      do k = 2, nm
        cdy(k) = cby(k-1) - k / z * cby(k)
      end do

      return
      end

	  
      subroutine cjynb ( n, z, nm, cbj, cdj, cby, cdy )

c*********************************************************************72
c
cc CJYNB: Bessel functions, derivatives, Jn(z) and Yn(z) of complex argument.
c
c  Licensing:
c
c    This routine is copyrighted by Shanjie Zhang and Jianming Jin.  However, 
c    they give permission to incorporate this routine into a user program 
c    provided that the copyright is acknowledged.
c
c  Modified:
c
c    03 August 2012
c
c  Author:
c
c    Shanjie Zhang, Jianming Jin
c
c  Reference:
c
c    Shanjie Zhang, Jianming Jin,
c    Computation of Special Functions,
c    Wiley, 1996,
c    ISBN: 0-471-11963-6,
c    LC: QA351.C45.
c 
c  Parameters:
c
c    Input, integer N, the order of Jn(z) and Yn(z).
c
c    Input, complex*16 Z, the argument of Jn(z) and Yn(z).
c
c    Output, integer NM, the highest order computed.
c
c    Output, complex*16 CBJ(0:N), CDJ(0:N), CBY(0:N), CDY(0:N), 
c    the values of Jn(z), Jn'(z), Yn(z), Yn'(z).
c
      implicit none

      integer n

      double precision a(4)
      double precision a0
      double precision a1(4)
      double precision b(4)
      double precision b1(4)
      complex*16 cbj(0:n)
      complex*16 cbj0
      complex*16 cbj1
      complex*16 cbjk
      complex*16 cbs
      complex*16 cby(0:n)
      complex*16 cby0
      complex*16 cby1
      complex*16 cdj(0:n)
      complex*16 cdy(0:n)
      complex*16 ce
      complex*16 cf
      complex*16 cf1
      complex*16 cf2
      complex*16 cp0
      complex*16 cp1
      complex*16 cq0
      complex*16 cq1
      complex*16 cs0
      complex*16 csu
      complex*16 csv
      complex*16 ct1
      complex*16 ct2
      complex*16 cu
      complex*16 cyy
      double precision el
      integer k
      integer m
      integer msta1
      integer msta2
      integer nm
      double precision pi
      double precision r2p
      double precision y0
      complex*16 z

      save a
      save a1
      save b
      save b1

      data a    / -0.7031250000000000D-01, 0.1121520996093750D+00,
     &            -0.5725014209747314D+00, 0.6074042001273483D+01/

      data a1    / 0.1171875000000000D+00,-0.1441955566406250D+00,
     &             0.6765925884246826D+00,-0.6883914268109947D+01/

      data b     / 0.7324218750000000D-01,-0.2271080017089844D+00,
     &             0.1727727502584457D+01,-0.2438052969955606D+02/

      data b1    / -0.1025390625000000D+00,0.2775764465332031D+00,
     &             -0.1993531733751297D+01,0.2724882731126854D+02/

      el = 0.5772156649015329D+00
      pi = 3.141592653589793D+00
      r2p = 0.63661977236758D+00
      y0 = abs ( dimag ( z ) )
      a0 = cdabs ( z )
      nm = n

      if ( a0 .lt. 1.0D-100 ) then
        do k = 0, n
          cbj(k) = cmplx ( 0.0D+00, 0.0D+00 )
          cdj(k) = cmplx ( 0.0D+00, 0.0D+00 )
          cby(k) = - cmplx ( 1.0D+30, 0.0D+00 )
          cdy(k) = cmplx ( 1.0D+30, 0.0D+00 )
        end do
        cbj(0) = cmplx ( 1.0D+00, 0.0D+00 )
        cdj(1) = cmplx ( 0.5D+00, 0.0D+00 )
        return
      end if

      if ( a0 .le. 300.0D+00 .or. 80 .lt. n ) then

        if ( n .eq. 0 ) then
          nm = 1
        end if
        m = msta1 ( a0, 200 )
        if ( m .lt. nm ) then
          nm = m
        else
          m = msta2 ( a0, nm, 15 )
        end if

        cbs = cmplx ( 0.0D+00, 0.0D+00 )
        csu = cmplx ( 0.0D+00, 0.0D+00 )
        csv = cmplx ( 0.0D+00, 0.0D+00 )
        cf2 = cmplx ( 0.0D+00, 0.0D+00 )
        cf1 = cmplx ( 1.0D-30, 0.0D+00 )

        do k = m, 0, -1
          cf = 2.0D+00 * ( k + 1.0D+00 ) / z * cf1 - cf2
          if ( k .le. nm ) then
            cbj(k) = cf
          end if
          if ( k .eq. 2 * int ( k / 2 ) .and. k .ne. 0 ) then
            if ( y0 .le. 1.0D+00 ) then
              cbs = cbs + 2.0D+00 * cf
            else
              cbs = cbs + ( -1.0D+00 ) ** ( k / 2 ) * 2.0D+00 * cf
            end if
            csu = csu + ( -1.0D+00 ) ** ( k / 2 ) * cf / k
          else if ( 1 .lt. k ) then
            csv = csv + ( -1.0D+00 ) ** ( k / 2 ) * k 
     &        / ( k * k - 1.0D+00 ) * cf
          end if
          cf2 = cf1
          cf1 = cf
        end do

        if ( y0 .le. 1.0D+00 ) then
          cs0 = cbs + cf
        else
          cs0 = ( cbs + cf ) / cdcos ( z )
        end if

        do k = 0, nm
          cbj(k) = cbj(k) / cs0
        end do

        ce = cdlog ( z / 2.0D+00 ) + el
        cby(0) = r2p * ( ce * cbj(0) - 4.0D+00 * csu / cs0 )
        cby(1) = r2p * ( - cbj(0) / z + ( ce - 1.0D+00 ) * cbj(1) 
     &    - 4.0D+00 * csv / cs0 )

      else

        ct1 = z - 0.25D+00 * pi
        cp0 = cmplx ( 1.0D+00, 0.0D+00 )
        do k = 1, 4
          cp0 = cp0 + a(k) * z ** ( - 2 * k )
        end do
        cq0 = -0.125D+00 / z
        do k = 1, 4
          cq0 = cq0 + b(k) * z ** ( - 2 * k - 1 )
        end do
        cu = cdsqrt ( r2p / z )
        cbj0 = cu * ( cp0 * cdcos ( ct1 ) - cq0 * cdsin ( ct1 ) )
        cby0 = cu * ( cp0 * cdsin ( ct1 ) + cq0 * cdcos ( ct1 ) )
        cbj(0) = cbj0
        cby(0) = cby0
        ct2 = z - 0.75D+00 * pi
        cp1 = cmplx ( 1.0D+00, 0.0D+00 )
        do k = 1, 4
          cp1 = cp1 + a1(k) * z ** ( - 2 * k )
        end do
        cq1 = 0.375D+00 / z
        do k = 1, 4
          cq1 = cq1 + b1(k) * z ** ( - 2 * k - 1 )
        end do
        cbj1 = cu * ( cp1 * cdcos ( ct2 ) - cq1 * cdsin ( ct2 ) )
        cby1 = cu * ( cp1 * cdsin ( ct2 ) + cq1 * cdcos ( ct2 ) )
        cbj(1) = cbj1
        cby(1) = cby1
        do k = 2, nm
          cbjk = 2.0D+00 * ( k - 1.0D+00 ) / z * cbj1 - cbj0
          cbj(k) = cbjk
          cbj0 = cbj1
          cbj1 = cbjk
        end do
      end if

      cdj(0) = -cbj(1)
      do k = 1, nm
        cdj(k) = cbj(k-1) - k / z * cbj(k)
      end do

      if ( 1.0D+00 .lt. cdabs ( cbj(0) ) ) then
        cby(1) = ( cbj(1) * cby(0) - 2.0D+00 / ( pi * z ) ) / cbj(0)
      end if

      do k = 2, nm
        if ( cdabs ( cbj(k-2) ) .le. cdabs ( cbj(k-1) ) ) then
          cyy = ( cbj(k) * cby(k-1) - 2.0D+00 / ( pi * z ) ) / cbj(k-1)
        else
          cyy = ( cbj(k) * cby(k-2) - 4.0D+00 * ( k - 1.0D+00 )
     &      / ( pi * z * z ) ) / cbj(k-2)
        end if
        cby(k) = cyy
      end do

      cdy(0) = -cby(1)
      do k = 1, nm
        cdy(k) = cby(k-1) - k / z * cby(k)
      end do

      return
      end


      subroutine cjy01 ( z, cbj0, cdj0, cbj1, cdj1, cby0, cdy0, 
     & cby1, cdy1 )

c*********************************************************************72
c
cc CJY01: Bessel functions, derivatives, J0(z), J1(z), Y0(z), Y1(z), complex argument.
c
c  Licensing:
c
c    This routine is copyrighted by Shanjie Zhang and Jianming Jin.  However, 
c    they give permission to incorporate this routine into a user program 
c    provided that the copyright is acknowledged.
c
c  Modified:
c
c    02 August 2012
c
c  Author:
c
c    Shanjie Zhang, Jianming Jin
c
c  Reference:
c
c    Shanjie Zhang, Jianming Jin,
c    Computation of Special Functions,
c    Wiley, 1996,
c    ISBN: 0-471-11963-6,
c    LC: QA351.C45.
c 
c  Parameters:
c
c    Input, complex*16 Z, the argument.
c
c    Output, complex*16 CBJ0, CDJ0, CBJ1, CDJ1, CBY0, CDY0, CBY1, CDY1,
c    the values of J0(z), J0'(z), J1(z), J1'(z), Y0(z), Y0'(z), Y1(z), Y1'(z).
c
      implicit none

      double precision a(12)
      double precision a0
      double precision a1(12)
      double precision b(12)
      double precision b1(12)
      complex*16 cbj0
      complex*16 cbj1
      complex*16 cby0
      complex*16 cby1
      complex*16 cdj0
      complex*16 cdj1
      complex*16 cdy0
      complex*16 cdy1
      complex*16 ci
      complex*16 cp
      complex*16 cp0
      complex*16 cp1
      complex*16 cq0
      complex*16 cq1
      complex*16 cr
      complex*16 cs
      complex*16 ct1
      complex*16 ct2
      complex*16 cu
      double precision el
      integer k
      integer k0
      double precision pi
      double precision rp2
      double precision w0
      double precision w1
      complex*16 z
      complex*16 z1
      complex*16 z2

      save a
      save a1
      save b
      save b1

      data a     /-0.703125D-01,0.112152099609375D+00,
     &            -0.5725014209747314D+00,0.6074042001273483D+01,
     &            -0.1100171402692467D+03,0.3038090510922384D+04,
     &            -0.1188384262567832D+06,0.6252951493434797D+07,
     &            -0.4259392165047669D+09,0.3646840080706556D+11,
     &            -0.3833534661393944D+13,0.4854014686852901D+15/

      data a1     /0.1171875D+00,-0.144195556640625D+00,
     &             0.6765925884246826D+00,-0.6883914268109947D+01,
     &             0.1215978918765359D+03,-0.3302272294480852D+04,
     &             0.1276412726461746D+06,-0.6656367718817688D+07,
     &             0.4502786003050393D+09,-0.3833857520742790D+11,
     &             0.4011838599133198D+13,-0.5060568503314727D+15/

      data b     / 0.732421875D-01,-0.2271080017089844D+00,
     &             0.1727727502584457D+01,-0.2438052969955606D+02,
     &             0.5513358961220206D+03,-0.1825775547429318D+05,
     &             0.8328593040162893D+06,-0.5006958953198893D+08,
     &             0.3836255180230433D+10,-0.3649010818849833D+12,
     &             0.4218971570284096D+14,-0.5827244631566907D+16/

      data b1     /-0.1025390625D+00,0.2775764465332031D+00,
     &             -0.1993531733751297D+01,0.2724882731126854D+02,
     &             -0.6038440767050702D+03,0.1971837591223663D+05,
     &             -0.8902978767070678D+06,0.5310411010968522D+08,
     &             -0.4043620325107754D+10,0.3827011346598605D+12,
     &             -0.4406481417852278D+14,0.6065091351222699D+16/

      pi = 3.141592653589793D+00
      el = 0.5772156649015329D+00
      rp2 = 2.0D+00 / pi
      ci = cmplx ( 0.0D+00, 1.0D+00 )
      a0 = cdabs ( z )
      z2 = z * z
      z1 = z

      if ( a0 .eq. 0.0D+00 ) then
        cbj0 = cmplx ( 1.0D+00, 0.0D+00 )
        cbj1 = cmplx ( 0.0D+00, 0.0D+00 )
        cdj0 = cmplx ( 0.0D+00, 0.0D+00 )
        cdj1 = cmplx ( 0.5D+00, 0.0D+00 )
        cby0 = - cmplx ( 1.0D+30, 0.0D+00 )
        cby1 = - cmplx ( 1.0D+30, 0.0D+00 )
        cdy0 = cmplx ( 1.0D+30, 0.0D+00 )
        cdy1 = cmplx ( 1.0D+30, 0.0D+00 )
        return
      end if

      if ( real ( z ) .lt. 0.0D+00 ) then
        z1 = -z
      end if

      if ( a0 .le. 12.0D+00 ) then

        cbj0 = cmplx ( 1.0D+00, 0.0D+00 )
        cr = cmplx ( 1.0D+00, 0.0D+00 )
        do k = 1, 40
          cr = -0.25D+00 * cr * z2 / ( k * k )
          cbj0 = cbj0 + cr
          if ( cdabs ( cr ) .lt. cdabs ( cbj0 ) * 1.0D-15 ) then
            go to 10
          end if
        end do

10      continue

        cbj1 = cmplx ( 1.0D+00, 0.0D+00 )
        cr = cmplx ( 1.0D+00, 0.0D+00 )
        do k = 1, 40
          cr = -0.25D+00 * cr * z2 / ( k * ( k + 1.0D+00 ) )
          cbj1 = cbj1 + cr
          if ( cdabs ( cr ) .lt. cdabs ( cbj1 ) * 1.0D-15 ) then
            go to 20
          end if
        end do

20      continue

        cbj1 = 0.5D+00 * z1 * cbj1
        w0 = 0.0D+00
        cr = cmplx ( 1.0D+00, 0.0D+00 )
        cs = cmplx ( 0.0D+00, 0.0D+00 )
        do k = 1, 40
          w0 = w0 + 1.0D+00 / k
          cr = -0.25D+00 * cr / ( k * k ) * z2
          cp = cr * w0
          cs = cs + cp
          if ( cdabs ( cp ) .lt. cdabs ( cs ) * 1.0D-15 ) then
            go to 30
          end if
        end do

30      continue

        cby0 = rp2 * ( cdlog ( z1 / 2.0D+00 ) + el ) * cbj0 - rp2 * cs
        w1 = 0.0D+00
        cr = cmplx ( 1.0D+00, 0.0D+00 )
        cs = cmplx ( 1.0D+00, 0.0D+00 )
        do k = 1, 40
          w1 = w1 + 1.0D+00 / k
          cr = -0.25D+00 * cr / ( k * ( k + 1 ) ) * z2
          cp = cr * ( 2.0D+00 * w1 + 1.0D+00 / ( k + 1.0D+00 ) )
          cs = cs + cp
          if ( cdabs ( cp ) .lt. cdabs ( cs ) * 1.0D-15 ) then
            go to 40
          end if
        end do

40      continue

        cby1 = rp2 * ( ( cdlog ( z1 / 2.0D+00 ) + el ) * cbj1
     &    - 1.0D+00 / z1 - 0.25D+00 * z1 * cs )

      else

        if ( a0 .lt. 35.0D+00 ) then
          k0 = 12
        else if ( a0 .lt. 50.0D+00 ) then
          k0 = 10
        else
          k0 = 8
        end if

        ct1 = z1 - 0.25D+00 * pi
        cp0 = cmplx ( 1.0D+00, 0.0D+00 )
        do k = 1, k0
          cp0 = cp0 + a(k) * z1 ** ( - 2 * k )
        end do
        cq0 = -0.125D+00 / z1
        do k = 1, k0
          cq0 = cq0 + b(k) * z1 ** ( - 2 * k - 1 )
        end do
        cu = cdsqrt ( rp2 / z1 )
        cbj0 = cu * ( cp0 * cdcos ( ct1 ) - cq0 * cdsin ( ct1 ) )
        cby0 = cu * ( cp0 * cdsin ( ct1 ) + cq0 * cdcos ( ct1 ) )
        ct2 = z1 - 0.75D+00 * pi
        cp1 = cmplx ( 1.0D+00, 0.0D+00 )
        do k = 1, k0
          cp1 = cp1 + a1(k) * z1 ** ( - 2 * k )
        end do
        cq1 = 0.375D+00 / z1
        do k = 1, k0
          cq1 = cq1 + b1(k) * z1 ** ( - 2 * k - 1 )
        end do
        cbj1 = cu * ( cp1 * cdcos ( ct2 ) - cq1 * cdsin ( ct2 ) )
        cby1 = cu * ( cp1 * cdsin ( ct2 ) + cq1 * cdcos ( ct2 ) )

      end if

      if ( real ( z ) .lt. 0.0D+00 ) then
        if ( dimag ( z ) .lt. 0.0D+00 ) then
          cby0 = cby0 - 2.0D+00 * ci * cbj0
          cby1 = - ( cby1 - 2.0D+00 * ci * cbj1 )
        else
          cby0 = cby0 + 2.0D+00 * ci * cbj0
          cby1 = - ( cby1 + 2.0D+00 * ci * cbj1 )
        end if
        cbj1 = -cbj1
      end if

      cdj0 = -cbj1
      cdj1 = cbj0 - 1.0D+00 / z * cbj1
      cdy0 = -cby1
      cdy1 = cby0 - 1.0D+00 / z * cby1

      return
      end

	  
      function msta1 ( x, mp )

c*********************************************************************72
c
cc MSTA1 determines a backward recurrence starting point for Jn(x).
c
c  Discussion:
c
c    This procedure determines the starting point for backward  
c    recurrence such that the magnitude of    
c    Jn(x) at that point is about 10^(-MP).
c
c  Licensing:
c
c    This routine is copyrighted by Shanjie Zhang and Jianming Jin.  However, 
c    they give permission to incorporate this routine into a user program 
c    provided that the copyright is acknowledged.
c
c  Modified:
c
c    08 July 2012
c
c  Author:
c
c    Shanjie Zhang, Jianming Jin
c
c  Reference:
c
c    Shanjie Zhang, Jianming Jin,
c    Computation of Special Functions,
c    Wiley, 1996,
c    ISBN: 0-471-11963-6,
c    LC: QA351.C45.
c
c  Parameters:
c
c    Input, double precision X, the argument.
c
c    Input, integer MP, the negative logarithm of the desired magnitude.
c
c    Output, integer MSTA1, the starting point.
c
      implicit none

      double precision a0
      double precision envj
      double precision f
      double precision f0
      double precision f1
      integer it
      integer mp
      integer msta1
      integer n0
      integer n1
      integer nn
      double precision x

      a0 = abs ( x )
      n0 = int ( 1.1D+00 * a0 ) + 1
      f0 = envj ( n0, a0 ) - mp
      n1 = n0 + 5
      f1 = envj ( n1, a0 ) - mp
      do it = 1, 20       
        nn = n1 - ( n1 - n0 ) / ( 1.0D+00 - f0 / f1 )                  
        f = envj ( nn, a0 ) - mp
        if ( abs ( nn - n1 ) .lt. 1 ) then
          go to 10
        end if
        n0 = n1
        f0 = f1
        n1 = nn
        f1 = f
      end do

 10   continue

      msta1 = nn

      return
      end
      function msta2 ( x, n, mp )

c*********************************************************************72
c
cc MSTA2 determines a backward recurrence starting point for Jn(x).
c
c  Discussion:
c
c    This procedure determines the starting point for a backward
c    recurrence such that Jn(x) has MP significant digits.
c
c    Jianming Jin supplied a modification to this code on 12 January 2016.
c
c  Licensing:
c
c    This routine is copyrighted by Shanjie Zhang and Jianming Jin.  However, 
c    they give permission to incorporate this routine into a user program 
c    provided that the copyright is acknowledged.
c
c  Modified:
c
c    14 January 2016
c
c  Author:
c
c    Shanjie Zhang, Jianming Jin
c
c  Reference:
c
c    Shanjie Zhang, Jianming Jin,
c    Computation of Special Functions,
c    Wiley, 1996,
c    ISBN: 0-471-11963-6,
c    LC: QA351.C45.
c
c  Parameters:
c
c    Input, double precision X, the argument of Jn(x).
c
c    Input, integer N, the order of Jn(x).
c
c    Input, integer MP, the number of significant digits.
c
c    Output, integer MSTA2, the starting point.
c
      implicit none

      double precision a0
      double precision ejn
      double precision envj
      double precision f
      double precision f0
      double precision f1
      double precision hmp
      integer it
      integer mp
      integer msta2
      integer n
      integer n0
      integer n1
      integer nn
      double precision obj
      double precision x

      a0 = abs ( x )
      hmp = 0.5D+00 * mp
      ejn = envj ( n, a0 )

      if ( ejn .le. hmp ) then
        obj = mp
c
c  Original code:
c
c       n0 = int ( 1.1D+00 * a0 )
c
c  Updated code:
c
        n0 = int ( 1.1D+00 * a0 ) + 1
      else
        obj = hmp + ejn
        n0 = n
      end if

      f0 = envj ( n0, a0 ) - obj
      n1 = n0 + 5
      f1 = envj ( n1, a0 ) - obj

      do it = 1, 20
        nn = n1 - ( n1 - n0 ) / ( 1.0D+00 - f0 / f1 )
        f = envj ( nn, a0 ) - obj
        if ( abs ( nn - n1 ) .lt. 1 ) then
          go to 10
        end if
        n0 = n1
        f0 = f1
        n1 = nn
        f1 = f
      end do

10    continue

      msta2 = nn + 10

      return
      end
      function envj ( n, x )

c*********************************************************************72
c
cc ENVJ is a utility function used by MSTA1 and MSTA2.
c
c  Discussion:
c
c    ENVJ estimates -log(Jn(x)) from the estimate
c    Jn(x) approx 1/sqrt(2*pi*n) * ( e*x/(2*n))^n
c
c  Licensing:
c
c    This routine is copyrighted by Shanjie Zhang and Jianming Jin.  However, 
c    they give permission to incorporate this routine into a user program 
c    provided that the copyright is acknowledged.
c
c  Modified:
c
c    14 January 2016
c
c  Author:
c
c    Shanjie Zhang, Jianming Jin
c    Modifications suggested by Vincent Lafage, 11 January 2016.
c
c  Reference:
c
c    Shanjie Zhang, Jianming Jin,
c    Computation of Special Functions,
c    Wiley, 1996,
c    ISBN: 0-471-11963-6,
c    LC: QA351.C45.
c
c  Parameters:
c
c    Input, integer N, the order of the Bessel function.
c
c    Input, double precision X, the absolute value of the argument.
c
c    Output, double precision ENVJ, the value.
c
      implicit none

      double precision envj
      double precision logten
      integer n
      double precision n_r8
      double precision r8_gamma_log
      double precision x
c
c  Original code
c
      if ( .true. ) then

        envj = 0.5D+00 * log10 ( 6.28D+00 * n ) 
     &    - n * log10 ( 1.36D+00 * x / n )
c
c  Modification suggested by Vincent Lafage.
c
      else

        n_r8 = dble ( n )
        logten = log ( 10.0D+00 )

        envj = r8_gamma_log ( n_r8 + 1.0D+00 ) / logten 
     &    - n_r8 * log10 ( x )

      end if

      return
      end



