%% ENAE 404 0101 Jenna Omar HW #2 


%NOTE: There was some issue with publishing the code thru matlab so I took
%screenshots of the plots and will put code copy pasted into google doc

%% Question 2 
% 2. Write a Matlab (or other) function to convert from Cartesian coordinates to orbital elements.
%
%
% i.) Using subplot, plot the osculating orbital elements for the orbit of Didymos from HW0.
% ii.) Describe why your plots make sense (reference both the time variation of the orbital elements as
%  well as the plot of the orbit in 3D space) 

%For description of why the plots make sense see written paper solu'n

%ADDED NOTE FOR Q2ii.) Also for the 3d orbit it makes sense because shows
%continuous flight thru space 


%Using Function to convert Didymos from HW0~~~~~~~~~
stepsize= 1000;   %MAKE LARGER TO SPEED UP
total_seconds = 70000000;
tolerance= 1e-13;
options= odeset('RelTol',tolerance, 'AbsTol',tolerance);

%for Didymos Orbit central body is sun 

us= 1.32712*10^11;
    %GM=mu [km^3/s^2
 % R = [rx,ry,rz,rdotx,rdoty,rdotz];
 %Rdot = [rdotx , rdoty, rdotz, r(1)*u/nR ....
 %R is system state vector RV= [R V] ;


%get orbit of Didymos 
R0_Di = [-2.39573e8 ; -2.35661e8 ; 9.54384e6 ; 1.24732e1 ; -9.74427; -8.78661e-1];
trange_di=0:stepsize:total_seconds;
% for some reason ode45 kept giving an error so we will try a "stiffer" ode 
% [t_di,RV_di]=ode45(@eqms,trange_di,R0_Di,options);

%NOTE: if precision is an issue could also use ode113 

[t_di,RV_di]=ode15s(@eqms,trange_di,R0_Di,options);
%seperate state vector into r and v (easier to debug and input into
%conversion to OE function
r_di=RV_di(:,1:3);
v_di=RV_di(:,4:6);

%OE function call for Didymos mu=us : Need to use while loop to run function each time
% for t_di 
funiter=1; mat_init_sz=zeros(length(r_di), 1);
    %intialize loop variable and column vectors for the orbital 
    %elements to be stored to in while loop

a_dit=mat_init_sz; 
e_dit=mat_init_sz; 
nu_dit=mat_init_sz; %these all should be dim(RV_di, 1)
i_dit=mat_init_sz; 
Ohm_dit=mat_init_sz; 
w_dit=mat_init_sz; 
    %intialization of how many times we run the function ie each time step
    %value 


while funiter<=length(r_di)
    [a_di, e_di, nu_di , i_di, Ohm_di, w_di ] = cart2oe(r_di(funiter,1:3),v_di(funiter,1:3),us);
    a_dit(funiter,:)=a_di;
    e_dit(funiter,:)=e_di;
    nu_dit(funiter,:)=nu_di;
    i_dit(funiter,:)=i_di;
    Ohm_dit(funiter,:)=Ohm_di;
    w_dit(funiter,:)=w_di;
     
    
    
    funiter=funiter+1;
    percentageleft= (funiter*stepsize-total_seconds)/(total_seconds)*100 ;
        %NOTE MUTE THESE TWO LINES IF PUBLISHING
    
    %used to see progression thru orbit of cart2oe if we want to move
        % faster can increase tolerance in cart2oe function or increase
        % step size for numerical integration 
end
    %end of loop thru time step values and run cart2oe function and store
    %values 



%6 elements (2 of which are not angle measures) 
% so we will plot as 2 figures : 1x2 subplots and 2x2 

% PLOTS 
%PLOT allocation~~~

figure(1) % a and e 

subplot(2,2,1)
plot(t_di,a_dit)
ytickangle(45)
title("Q2i a(t) vs t")
ylabel("semi-major axis (km)")
xlabel('time(sec)')
yticks('auto')

subplot(2,2,2)
plot(t_di,e_dit)
ytickangle(45)
title("Q2i e(t) vs t")
ylabel("eccentricity (dimensionless)")
xlabel('time(sec)')
yticks('auto')


subplot(2,2,[3,4])
ylabel("angles (deg)")
plot(t_di,nu_dit,'b',t_di,i_dit,'r', t_di, Ohm_dit, 'g', t_di, w_dit, 'k')
title("Angle Orbital elements over time (deg)")
legend('true anomaly', 'inclination', 'RAAN', 'Arg. of Periapsis')
xlabel('time(sec)')






%% Question 3
%Write a Matlab (or other) function to convert from orbital elements to Cartesian coordinates. Propagate
 %the following orbit (about Earth) for one period. State the period of the orbit, plot the orbit in 3D (use
 %the ‘axis equal’ command), plot the deviation of the energy as compared to the initial energy (Ei −E0),
 %and plot the osculating orbital elements.
 % a=20,000km
 % e=0.4
 % i=100◦
 % Ω=30◦
 % ω=15◦
 % ν=15

 %Function definition is below with other function defintions
 

 a3= 2e4 ; e3=.4; i3=100 ; ohm3=30 ; w3=15; nu3= 15; 

 [r03, v03]=oe2cart(a3 , e3, nu3 , i3, ohm3, w3 , 3.986e5  );
%````b="Done running oe2cart for Q3....."%%%for debugging


R0_3=transpose([r03, v03]) ;
%now that we have r and v in inertial frame plug into 2bp integrator 

T=2*pi*(a3*a3*a3/3.986e5) 
%period of general ellipse (Leave unmuted to show in final)

%Propogate and plot

stepsize3= 1000;   %MAKE LARGER TO SPEED UP
total_seconds3 = T;
tolerance= 1e-13;
options= odeset('RelTol',tolerance, 'AbsTol',tolerance);

%for Q3 Orbit central body is earth 

%u=3.986e5
    %GM=mu [km^3/s^2
 % R = [rx,ry,rz,rdotx,rdoty,rdotz];
 %Rdot = [rdotx , rdoty, rdotz, r(1)*u/nR ....
 %R is system state vector RV= [R V] ;


%get orbit of Given orbit 
trange_3=0:stepsize3:total_seconds3;
[t_3,RV_3]=ode45(@eqme,trange_3,R0_3,options);




E0=-3.986e5/2/a3; %initial energy from problem 
%time step value is calculated in while loop (change in E at each t)



%seperate state vector into r and v (easier to debug and input into
%conversion to OE function
r_3=RV_3(:,1:3);
v_3=RV_3(:,4:6);

%OE function call for Didymos mu=us : Need to use while loop to run function each time
% for t_di 
funiter=1; mat_init_sz=zeros(length(r_3), 1);
    %intialize loop variable and column vectors for the orbital 
    %elements to be stored to in while loop

a_3t=mat_init_sz; 
e_3t=mat_init_sz; 
nu_3t=mat_init_sz; %these all should be dim(RV_di, 1)
i_3t=mat_init_sz; 
Ohm_3t=mat_init_sz; 
w_3t=mat_init_sz; 
dE_3t=mat_init_sz;
    %intialization of how many times we run the function ie each time step
    %value 


while funiter<=length(mat_init_sz)
    [a_3, e_3, nu_3 , i_3, Ohm_3, w_3 ] = cart2oe(r_3(funiter,:),v_3(funiter,:),3.986e5);
    a_3t(funiter,:)=a_3;
    e_3t(funiter,:)=e_3;
    nu_3t(funiter,:)=nu_3;
    i_3t(funiter,:)=i_3;
    Ohm_3t(funiter,:)=Ohm_3;
    w_3t(funiter,:)=w_3;
    
    dE_3t(funiter,:)= -3.986e5/2/a_3-E0;
    



    funiter=funiter+1;
    percentageleft_3= (funiter*stepsize3-total_seconds3)/(total_seconds3)*100 ;
        %used to see progression thru orbit of cart2oe if we want to move
        % faster can increase tolerance in cart2oe function or increase
        % step size for numerical integration 
end
    %end of loop thru time step values and run cart2oe function and store
    %values 



%6 elements (2 of which are not angle measures) 
% so we will plot as 2 figures : 1x2 subplots and 2x2 

% PLOTS 
%PLOT allocation~~~


figure(3) % oscillating orbital elements 

subplot(2,2,1)
plot(t_3,a_3t)
title("Q3) a(t) vs t")
ylabel("semi-major axis (km)")
yticks('auto')
ytickangle(45)


subplot(2,2,2)
plot(t_3,e_3t)
title("Q3) e(t) vs t")
ylabel("eccentricity (dimensionless)")
yticks('auto')
ytickangle(45)




subplot(2,2,[3,4])

ylabel("angle measurements  (deg)")
plot(t_3,nu_3t,'b',t_3,i_3t,'r', t_3, Ohm_3t, 'g', t_3, w_3t, 'k')
title("q3) Angle Orbital elements over time (deg)")
legend('true anomaly', 'inclination', 'RAAN', 'Arg. of Periapsis')






%seperate state vector into directional r and v (easier to debug and input into
%conversion to OE function and plot 
x_3=RV_3(:,1);
y_3=RV_3(:,2);
z_3=RV_3(:,3);



%3D plot of orbit propogation 
figure (4);
axis equal


plot3(x_3,y_3,z_3,'k')
xlabel('x')
ylabel('y')
zlabel('z')
title('Two-Body Orbit q3) Jenna Omar (km)')


grid minor 
view(30,30)

%plot deviation of of energy 

figure(5)

plot(t_3,dE_3t )
xlabel("time(sec)")
ylabel("Specific Energy difference from intial (J/kg)")
ytickangle(45)
title("Q3) change in Specific Energy over time")





%TEST FOR CART2OE FUNCTION

%USING Values from q1 as a function test should match values on paper solun
%%%rq1=[3634.1; 5926; 1206.6]; %km
%%%vq1=[-6.9049; 4.3136; 2.6163]; %km
%%%mue=  3.986e5 ;%km^3/s^2

%%%[aq1, eq1, nuq1, iq1, Ohmq1, wq1 ]= cart2oe(rq1,vq1,mue)
%sanity check these outputs^w/ q1 answer






%~~~~~~~~HELPER FUNCTIONS BELOW ~~~~~~~~~~~~~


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
    %end: Function cart2oe

 function Rdot = eqme(t, R)
    
    %length of just r vector 
    u= 3.986e5;
    r_mag=norm(R(1:3,1));
    Rdot = [R(4,1) ;R(5,1); R(6,1) ;-R(1,1)*u/r_mag^3; -R(2,1)*u/r_mag^3 ;-R(3,1)*u/r_mag^3] ;
 end 

 function Rdot = eqms(t, R)
    
    %length of just r vector 
   u=1.32712000e+11;
   r_mag=norm(R(1:3,1));
    Rdot = [R(4,1) ;R(5,1); R(6,1) ;-R(1,1)*u/r_mag^3; -R(2,1)*u/r_mag^3 ;-R(3,1)*u/r_mag^3] ;
 end 
function [r, v]=oe2cart(a , e, nu , i, Ohm, w , mu  )

        %function that takes keplerian orbital elements 
        % and gives cartesian elements of velocity and radius
    %Assume:
    %   units are: km,  s , degrees
    

    %Parameters:

    %Output: 
    %~~~~~~~~~~~~
    %   r (km): (3x1),  [rx; ry; rz]: Radius of the orbit in cartesian inertial frame
    %   v (km)  : (3x1),  [vx; vy; vz]: Velocity of the orbit in cartesian inertial frame
    

    %Input:
    %~~~~~~~~~~~~
    %   a:     semi-major axis (km)
    %   e:     ecentricity (dimensionles) 
    %   i:     inclination (deg): angle between angular momentum vector and z axis
    %   nu:    true anomaly (deg): angle between periapsis and space craft
    %           location 
    %   Ohm:   longitude of ascending node: the angle from x axis to the
    %           ascending node
    %   w:     argument of periapsis: angle from n to periapsis (w/in the
    %           orbital plane) in the direction of motion 
    %   mu (km^3/s^2) : gravitational parameter of the more massive celestial
    %                   body



%use oe to get v and r in pqw
p=a*(1-e*e); %semi latus rectum

cnu= cosd(nu);    snu=sind(nu);

r_mag=a*(1-e)*(1-e)/(1+e*cnu); %radius magnitude 


rpqw=r_mag.*[cnu, snu, 0];
vpqw=(mu/p)^.5.*[-snu, e+cnu, 0];


%intialize trig terms for euler rotation

cw= cosd(w);    sw=-sind(w);   %exploit trig identitiy: 
%                                   -sin(theta)= sin(-theta);  cos(theta)=cos(-theta)    
cOhm= cosd(Ohm);    sOhm=-sind(Ohm);  
ci= cosd(i);    si=-sind(i);  

%Rotational matricies for 3-1-3 rotation seqiemce (-w, -i, -ohm)

R3_ohm= [cOhm, sOhm, 0; -sOhm, cOhm, 0; 0, 0, 1 ];
R1_i= [1, 0, 0 ; 0,  ci , si; 0, -si, ci ];
R3_w= [cw, sw, 0; -sw, cw, 0; 0, 0, 1 ];
    %euler rotation sequence

Tpqw_I= R3_ohm*R1_i*R3_w;


%Transform to inertial frame 
r=Tpqw_I*transpose(rpqw);
v=Tpqw_I*transpose(vpqw);

end 
    %oe2cart function


%% Q8

%E= acos(((e+cos(nu))/(1+e*cos(nu)))) ;
%dt= (a^3/u)^.5*(2*pi*k+(Ef-e*sin(Ef)-(Ei-e*sin(Ei))));

