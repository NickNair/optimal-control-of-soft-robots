r = 0.03;

theta = linspace(0,2*pi,10);
x     = zeros(1,10);
y     = r*sin(theta);
z     = r*cos(theta);
pos_here   = [x;y;z;ones(1,10)];


x_here   = pos_here(1,:);
y_here   = pos_here(2,:);
z_here   = pos_here(3,:);

Xpatch(:,1) = x_here';
Ypatch(:,1) = y_here';
Zpatch(:,1) = z_here';

plot3(0,0,0);
hold on;

patch(Xpatch,Ypatch,Zpatch,'b','EdgeColor','none');