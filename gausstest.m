%% Q3 Keplers Prediction Problem

% General Algorithm to follow 
%   1. Guess final position of space craft 
%   2. Calculate time for travel based on final position guess
%   3. If the difference between final time and guessed time is greater 
%      than set tolerance => calculate x(n+1)  
       % Newton - Raphson Method 
%   4.  repeat 2 and 3 
%   5. calculate r1 and v1 using lagrange coefficents  

%
%ASSUME: ALL INPUTS ARE ENTERED IN UNITS OF DEGREES , KM OR SECONDS 
        

% in problem statement we are given OE's, and time for final position: 

%INPUTS: 
%~~~~~~~~~~~
%   a (km): semi major axis of orbit 
%   e (km): eccentricity of orbit 
%   i (deg): inclination of orbit  = angel between z axis and 
%       specific angular momentum vector 
%   ohm (deg), "capital omega" : right ascension of ascending node 
%   w (deg), "lower case omega" : argument of periapsis
%   nu_0 (deg) : true anomaly at initial position 

%   dt (sec) : change in time from initial to final position 
%              (time of flight)    
            % may need to change these units later with dimensional analysis 
%   mu (km^3/s^2): Gravitational parameter of more massive body

% OUTPUTS: 
%~~~~~~~~~~~
%   r1 (km): final position

r1q1=[-3.532331e3; -8.855940e3; 6.092515e2]; %km
nu1=4.4848; %rad 

%General Algorithm:
%1. pull orbital elements
%2. use nu w/ tof  and r1 and r2  w/ og gauss + lagrange coefficients 


r0=[4953.5; 9614.9 ; -817.98 ]; %km
v0=[-6.0961; .78261 ; .84293 ]; %km/s
dt=60*60;   %min*sec/min = seconds 
    %given initial conditions 

mu=3.986e5;
    %gravitational parameter for earth km^3/s^2)

[a_q1 , e_q1, nu0 , i_q1, Ohm_q1, w_q1 ] = cart2oe(transpose(r0),transpose(v0),mu);



[rf, vf] = keppred(a_q1 , e_q1 , i_q1, Ohm_q1, w_q1 , nu0 , dt , mu)


function [a , e, nu , i, Ohm, w ] = cart2oe(r,v,mu)

    %function that takes cartesian elements of velocity and radius and
    %gives keplerian orbital elements 
    %Assume:
    %   units are: km,  s , degrees
    

    %Parameters:

    %Input: 
    %~~~~~~~~~~~~
    %   r (km): (1x3),  [rx, ry, rz]: Radius of the orbit in cartesian inertial frame
    %   v (km)  : (1x3),  [vx, vy, vz]: Velocity of the orbit in cartesian inertial frame
    
    %   mu (km^3/s^2) : gravitational parameter of the more massive celestial
    %                   body

    %Output:
    %~~~~~~~~~~~~
    %   a:     semi-major axis (km)
    %   e_vec: ecentricity vector(km) : vector that points from focus to
    %          periapsis 
    %   e:     ecentricity (dimensionles) 
    %   


    %   i:     inclination (deg): angle between angular momentum vector and z axis
    %   nu:    true anomaly (deg): angle between periapsis and space craft
    %           location 
    %   Ohm:   longitude of ascending node: the angle from x axis to the
    %           ascending node
    %   w:     argument of periapsis: angle from n to periapsis (w/in the
    %           orbital plane) in the direction of motion 

 
    
    rx= r(1,1) ; ry=r(1,2) ; rz=r(1,3); 
    vx= v(1,1) ; vy=v(1,2) ; vz=v(1,3); 
        %seperate r and v into inertial directional components

    v_mag= (vx*vx+vy*vy+vz*vz)^.5; 
    r_mag= (rx*rx+ry*ry+rz*rz)^.5;    

    h_vec= [ry*vz-rz*vy,  rz*vx-rx*vz , rx*vy-ry*vx];
    hx= h_vec(1,1) ; hy=h_vec(1,2) ; hz=h_vec(1,3); 
    h= (hx*hx+hy*hy+hz*hz).^.5; 
       
        %Specific Angular Momentum Vector 
    
    x_vec= [vy*hz-vz*hy,  vz*hx-vx*hz , vx*hy-vy*hx];
    %%%~star_vec= (1/mu).*(x_vec);
    %%%~r_hat=(1/r_mag).*r;
           %~used for debugging x_vec, star_vec, and r_hat from written work

    e_vec= (1/mu).*(x_vec)-(r./r_mag);
    ex= e_vec(1,1) ; ey=e_vec(1,2) ; ez=e_vec(1,3); 
    e=(ex*ex+ey*ey+ez*ez)^.5; 
        %Eccentricity vector
   

    n_vec= [-hy,hx,0];
    nx= n_vec(1,1) ; ny=n_vec(1,2) ; nz=n_vec(1,3); 
    n= (nx*nx+ny*ny+nz*nz)^.5;  %magnitude
        %Ascending node vector 
    
    tol= .001; 
        %tolerance for defining numbers /rounding 
        %MAKE LARGER IF NEED TO SPEED UP

    if abs(e-1) <= tol  
        a= "inf";
            %check if value of ecentricty is at 1 or close to 1:
                %defined close to one as w/in range [.999,1.001 ]
    else 
        E=(.5*v_mag*v_mag)-(mu/r_mag) ;
        a = mu/(-2*E) ;
        %Total specific energy and semi major axis from visa - vi equation 
    end 
       %^end: if else statment for parabola check
    
    %conditionals to check 
    if abs(n)<=tol %check if inclined
        cond_n=1;
    else 
        cond_n=0;
    end

    if e>=tol   %check if eccentricity is not zero
        cond_e=1;
    else
        cond_e=0;
    end 
   
    %conditional (1 , 1) if both true checks if e is bigger than zero 
    % and h  

   %Case of elliptical equatorial 
   if cond_e==1 && cond_n==1 
        w=acosd(ex/e);
        if ey<0 
            w= 360-w; 
        end
           %checks if eccentricy vector points in negative y direction and
           % quadrant corrects if so
        
        i=0 ; Ohm=0; 
        %case for all elliptical equatorial
        
        nu= acosd((ex*rx+ey*ry+ez*rz)/(e*r_mag));
        if dot(r,v)<0
            nu= 360-nu; 
        
        end
        %quadrant correction for true anomaly 
   
   %if conditional 

   elseif cond_e==0 && cond_n==0  
       %e = 0 ; n_len > 0 : Circular inclined 
       i=acosd(hz/h);
       w=0; 
       Ohm=acosd(nx/n);
       
       if ny<0
           Ohm=360-Ohm;
           %Quadrant correction for Right Ascension of the Ascending Node 
           % check direction of n in y direction 
       end 
        %Ohm Quadrant check conditional 
       
        nu=acosd((nx*rx+ny*ry+nz*rz)/n/r_mag);
    
      
   elseif cond_e==0 && cond_n==1   
       % e=0 ; n_len=0 : Circular Equatorial 
       i=0; w=0 ; Ohm=0 ; 
       
       nu=acosd(rx/r_mag);
       if ry<0
           nu=360-nu; 
       end 
        %Quadrant correction for true anomaly check r in the y direction
   else
       %Elliptical Inclined
       i=acosd(hz/h);
       w=acosd((nx*ex+ny*ey+nz*ez)/n/e);
       Ohm=acosd(nx/n);
       nu=acosd((rx*ex+ry*ey+rz*ez)/e/r_mag);
       
       if ez <0 
           w=360-w;
           %Argument of Periapsis Quadrant Correction : Check e in z
           %direction
       end
        %Quadrant correction conditional (w)

        if ny<0
            Ohm=360-Ohm;
            %Right Ascension of Ascending Node Quadrant Correction: Check n
            %in y direction 

        end
         %Quadrant correction conditional (Ohm)

       if (rx*vx+ry*vy+rz*vz)<0
           nu=360-nu; 
       end
        %Quadrant correction for true anomaly by checking inner vector
        %product of Radius and Velocity      
    end 
        %end: Orbit Classification Conditionals  
end 
    %end: Function cart2oe~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

function [rf, vf] = keppred(a , e , i, ohm, w , nu_0 , dt , mu)
    t=0; %b/c given dt and not an inital time so set to 0 Could change if we were given dates 


 %bc nrg =0 for a parabola we run into issues with the calculations
    % (div by zero somewhere) so I will correct for it by setting e
    %to very close to 1 but not 1, so it is essentially the same number 
    %but wont cause the error there is probably a much better way to
    %fix this issue but I can't think of it rn. 

    if e==1
        e=e+.000001;

    end  




%E0=acos(((e+cosd(nu_0))/(1+e*cosd(nu_0))))
    %Calculate initial Eccentric anomaly(RAD),from intial true anomaly
    %(deg)  USED for debugging 

%n= (mu/a^3)^.5 ; USED for debugging
    %Calculate n: mean motion  (s^-1) 

%M0=E0 -e*sin(E0) ;
    % Calculate initial Mean anomaly (rad) USED for debugging


    nrg= -mu/2/a ;
    %Calculate Energy of the orbit (km^2/s^2)

    p= a*(1-e^2); 
    %Calculate Semi-Latus Rectum (km)

    h=(mu*p)^.5;    
    % Calculate specific angular momentum magnitude (km^2/s )
  

    r0= p/(1+e*cosd(nu_0)); 
    % Calculate magnitude of intial position (km) 


    r0_pqw =[r0*cosd(nu_0); r0*sind(nu_0); 0]; 
    % Calculate r0 in perifocal frame [r0p ; r0q; r0w] (km)

    v0_pqw = (mu/p)*[-sind(nu_0); e+cosd(nu_0); 0  ] ;   
     % Calculate v0 in perifocal frame  [v0p ; v0q; v0w] (km)

%Define our 3-1-3 rotation matricies R3(-w), R3(-big omega) ,
%R1(-inclination) : use negative angles because they are measured from the
%inertial frame axis to the perifocal frame axis 

    R3_negw = [cosd(-w) sind(-w) 0 ; -sind(-w) cosd(-w) 0 ; 0 0 1 ];
    R3_negO = [cosd(-ohm) sind(-ohm) 0 ; -sind(-ohm) cosd(-ohm) 0 ; 0 0 1 ];
    R1_negi =  [1 0 0 ; 0  cosd(-i) sind(-i) ; 0 -sind(-i) cosd(-i)];  

    Ti_pqw = R3_negO*R1_negi*R3_negw; 
%   Gives us Transformation matrix from perifocal frame -> inertial frame

    r0i= Ti_pqw*r0_pqw;
    v0i= Ti_pqw*v0_pqw ;
%   Calculates initial velocity and position vector in the inertial frame 


%Classify type of orbit based on energy 

    tol_e= .001 ;   %sets the tolerance for rounding on energy

    if nrg<=-tol_e %circle or ellipse (any value less than or equal to negative of the tolerance) 
        xn= mu^.5/a*dt; 

    
    elseif abs(nrg)<=tol_e %parabola (any value w/in (-tol, +tol) is essentially zero 
        h_vec=cross(r0i,v0i); 
        p=abs(h_vec)^2/mu;
        cot(2*s)=3*(mu/p^3)^.5*dt;
        tan(s)=tan(wb)^3; 
        xn=p^.5*2*cot(2*wb);

    else  %hyperbola 
        if dt<0 
            sign=-1;
        else 
            sign=1;
        end     
        %if else to find the sign of delta t and set to -1 or 1 

        xn=sign*(-a)^.5*log((-2*mu*dt/a)/(dot(r0i,v0i)+sign*(-mu*a)^.5*(1-r0/a)));
  
    end 
    %end of nrg conditionals to classify the orbit shape
    psi=xn^2/a;
%Next step Calculate C & S 

    if psi> 1e-6
        c= (1-cos(psi^.5))/psi ;
        s= (psi^.5-sin(psi^.5))/psi^1.5;
    elseif psi<-1e-6
        c=(1-cosh(-psi^.5))/psi ;
        s= (sinh(-psi^.5)-(-psi^.5))/-psi^1.5; 
    else %psi is essentially zero 
        c=1/2 ; s= 1/6;
    end 
    %end of psi conditionals to calculate c&s parameters 


%Conditional loop to update values of x 
    while abs(t-dt)>10 %seconds (tolerance can be subject to change) 
        r=xn^2*c+dot(r0i,v0i)/mu^.5*xn*(1-psi*s)+r0*(1-psi*c);
        dxdt=mu^.5/r;
        t=1/mu^.5*(xn^3*s+dot(r0i,v0i)/mu^.5*xn^2*c+r0*xn*(1-psi*s));
        xn=xn+(dt-t)*dxdt ;      %updates x (chi) newton raphson method 

    end %while loop 


%Calculate r1, v1 w/ lagrange coeff. 
    f= 1-xn^2/r0*c;
    g=t-xn^3/mu^.5*s;
    fdot= mu^.5/r0/r*xn*(psi*s-1);
    gdot=1-xn^2/r*c;


    rf= f*r0i+g*v0i;
    vf= fdot*r0i+gdot*v0i;
end 


