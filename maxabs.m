function result = maxabs(x,y)
%MAXABS returns the item with largest abs value
%
    if abs(x) > abs(y)
        result = x;
    else
        result =y;
    end
end