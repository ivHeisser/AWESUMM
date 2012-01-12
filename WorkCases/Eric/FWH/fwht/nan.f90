module nan

  interface isNaN
     module procedure isNaN_real4, isNaN_real8, &
          isNaN_complex4, isNAN_complex8, &
          isNaN_integer
  end interface

contains

  function isNaN_real4( num ) Result( isNaN )
    implicit none

    logical isNaN
    real(4) num

    if ((num+num .eq. num .and. abs(num) .gt. 1.e-20) .or. &
         .not.(num.lt.abs(num) .or. num.ge.0.e0)) then
       isNaN = .true.
    else
       isNaN = .false.
    end if

    return
  end function isNaN_real4


  function isNaN_real8( num ) Result( isNaN )
    implicit none

    logical isNaN
    real(8) num

    if ((num+num .eq. num .and. abs(num) .gt. 1.e-20) .or. &
         .not.(num.lt.abs(num) .or. num.ge.0.e0)) then
       isNaN = .true.
    else
       isNaN = .false.
    end if

    return
  end function isNaN_real8


  function isNaN_integer( num ) Result( isNaN )
    implicit none

    logical isNaN
    integer num

    if ((num+num .eq. num .and. abs(num) .gt. 1.e-20) .or. &
         .not.(num.lt.abs(num) .or. num.ge.0.e0)) then
       isNaN = .true.
    else
       isNaN = .false.
    end if

    return
  end function isNaN_integer


  function isNaN_complex4( num ) Result( isNaN )
    implicit none

    logical isNaN
    complex(4) num

    if( isNaN_real4(real(num)) .or. isNaN_real4(aimag(num)) ) then
       isNaN = .true.
    else
       isNaN = .false.
    end if

    return
  end function isNaN_complex4

  function isNaN_complex8( num ) Result( isNaN )
    implicit none

    logical isNaN
    complex(8) num

    if( isNaN_real8(dble(num)) .or. isNaN_real8(aimag(num)) ) then
       isNaN = .true.
    else
       isNaN = .false.
    end if

    return
  end function isNaN_complex8

end module nan
     

