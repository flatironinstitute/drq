c
c  This file contains the Chebyshev nodes, weights and transform
c  matrices (drq_chebexps) and the Chebyshev polynomials
c  (drq_chebpols) of the Rokhlin library: the part of DMK's
c  src/common/specialfunctions/chebexps.f with these
c  two routines, with the code unchanged.  The routines use default
c  integers (implicit real *8 (a-h,o-z) only), unlike the copy in
c  fmm3dbie, which declares integer *8 (i-n); integer arguments must
c  be of the default kind.
c  The routines are renamed with the prefix drq_ so that the library
c  can be linked with FMM3D and fmm3dbie, which contain routines of the
c  same names.
c
c
c
cccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
c
c               this is the end of the debugging code and the beginning
c               of the actual chebychev expansion routine
c
ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
c
c
c
        subroutine drq_chebexps(itype,n,x,u,v,whts)
        implicit real *8 (a-h,o-z)
        dimension x(1),whts(1),u(n,n),v(n,n)
c
c         this subroutine constructs the chebychev nodes
c         on the interval [-1,1], and the weights for the
c         corresponding order n quadrature. it also constructs
c         the matrix converting the coefficients
c         of a chebychev expansion into its values at the n
c         chebychev nodes. no attempt has been made to
c         make this code efficient, but its speed is normally
c         sufficient, and it is mercifully short.
c
c                 input parameters:
c
c  itype - the type of the calculation to be performed
c          itype=0 means that only the chebychev nodes are
c                  to be constructed.
c          itype=1 means that only the nodes and the weights
c                  are to be constructed
c          itype=2 means that the nodes, the weights, and
c                  the matrices u, v are to be constructed
c  n - the number of chebychev nodes and weights to be generated
c
c                 output parameters:
c
c  x - the order n chebychev nodes - computed independently
c          of the value of itype.
c  u - the n*n matrix converting the  values at of a polynomial of order
c         n-1 at n chebychev nodes into the coefficients of its
c         chebychev expansion - computed only in itype=2
c  v - the n*n matrix converting the coefficients
c         of an n-term chebychev expansion into its values at
c         n chebychev nodes (note that v is the inverse of u)
c          - computed only in itype=2
c  whts - the corresponding quadrature weights - computed only
c         if itype .ge. 1
c
c       . . . construct the chebychev nodes on the interval [-1,1]
c
        ZERO=0
        DONE=1
        pi=datan(done)*4
        h=pi/(2*n)
ccc        do 1200 i=n,1,-1
        do 1200 i=1,n
        t=(2*i-1)*h
        x(n-i+1)=dcos(t)
1200  CONTINUE
c
        if(itype .eq. 0) return
c
c        construct the weights of the quadrature
c        formula based on the chebychev nodes,
c        and also the matrix of the chebychev transform
c
c        . . . construct the first two rows of the matrix
c
        if(itype .le. 1) goto 1350
        do 1300 i=1,n
        u(1,i)=1
        u(2,i)=x(i)
 1300 continue
 1350 continue
c
c       construct all quadrature weights and the rest of the rows
c
        do 2000 i=1,n
c
c       construct the weight for the i-th node
c
        Tjm2=1
        Tjm1=x(i)
        whts(i)=2
c
        ic=-1
        do 1400 j=2,n-1
c
c       calculate the T_j(x(i))
c
        Tj=2*x(i)*Tjm1-Tjm2
c
        if(itype .eq. 2) u(j+1,i)=tj
c
        tjm2=tjm1
        tjm1=tj
c
c       calculate the contribution of this power to the
c       weight
c

        ic=-ic
        if(ic .lt. 0) goto 1400
        rint=-2*(done/(j+1)-done/(j-1))
        whts(i)=whts(i)-rint*tj
ccc        whts(i)=whts(i)+rint*tj
 1400 continue
        whts(i)=whts(i)/n
 2000 continue
           if(itype .ne. 2) return
c
c        now, normalize the matrix of the chebychev transform
c
        do 3000 i=1,n
c
        d=0
        do 2200 j=1,n
        d=d+u(i,j)**2
 2200 continue
        d=done/dsqrt(d)
        do 2400 j=1,n
        u(i,j)=u(i,j)*d
 2400 continue
 3000 continue
c
c        now, rescale the matrix
c
        ddd=2
        ddd=dsqrt(ddd)
        dd=n
        dd=done/dsqrt(dd/2)
        do 3400 i=1,n
        do 3200 j=1,n
        u(j,i)=u(j,i)*dd
 3200 continue
        u(1,i)=u(1,i)/ddd
 3400 continue
c
c        finally, construct the matrix v, converting the values at the
c        chebychev nodes into the coefficients of the chebychev
c        expansion
c
        dd=n
        dd=dd/2
        do 4000 i=1,n
        do 3800 j=1,n
        v(j,i)=u(i,j)*dd
 3800 continue
 4000 continue
c
        do 4600 i=1,n
        do 4400 j=1,n
c
        d=v(j,i)
        v(j,i)=u(j,i) *n/2
        u(j,i)=d/n*2
 4400 continue
 4600 continue
c
        do 5200 i=1,n
        v(1,i)=v(1,i)*2
 5200 continue
c
        do 5600 i=1,n
        do 5400 j=1,i-1
c
        d=u(j,i)
        u(j,i)=u(i,j)
        u(i,j)=d
c
        d=v(j,i)
        v(j,i)=v(i,j)
        v(i,j)=d
 5400 continue
 5600 continue
c
        return
        end
c
c
c
c
c
        subroutine drq_chebpols(x,n,pols)
        implicit real *8 (a-h,o-z)
        dimension pols(*)
c
        pkm1=1
        pk=x
c
        pk=1
        pkp1=x
c
c
c        if n=0 or n=1 - exit
c
        if(n .ge. 2) goto 1200
        pols(1)=1
        if(n .eq. 0) return
c
        pols(2)=x
        return
 1200 continue
c
        pols(1)=1
        pols(2)=x
c
c       n is greater than 2. conduct recursion
c
        do 2000 k=1,n-1
        pkm1=pk
        pk=pkp1
        pkp1=2*x*pk-pkm1
        pols(k+2)=pkp1
 2000 continue
c
        return
        end
