function y = fitDE_extract_rel(pop)
  pop_dxr = pop(:,4:end);
  y = pop_dxr(:,2*end/3+1:end);
end
