function result = maxabssgn(x,y,sgn)
%MAXABSSGN returns the larger of two values in magnitude but only if signs
% match sign, if not match signs, returns first number
    if sign(x) ~= sgn || sign(y) ~= sgn
        if sign(x) == 0 && sign(y) == sgn
            result = y;
        elseif sign(x) == sgn && sign(y) ~= sgn
            result = x;
        elseif sign(x) ~= sgn && sign(y) == sgn
            result = y;
        else
            result = 0;
        end
    else
        result = maxabs(x,y);
    end
end