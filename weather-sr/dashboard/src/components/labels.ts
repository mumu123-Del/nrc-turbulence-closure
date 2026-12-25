export const VARIABLES: Record<string, { label: string; unit: string }> = {
  "2m_temperature": { label: "2 米气温", unit: "K" },
  "10m_u_component_of_wind": { label: "10 米纬向风", unit: "m/s" },
  "10m_v_component_of_wind": { label: "10 米经向风", unit: "m/s" },
  mean_sea_level_pressure: { label: "海平面气压", unit: "Pa" },
};

export const REGIONS: Record<string, string> = {
  eastasia: "东亚（训练区域，独立年份）",
  europe: "欧洲（从未参与训练）",
  namerica: "北美（从未参与训练）",
};

export const METHODS: Record<string, string> = {
  bicubic: "双三次插值",
  lapse: "插值 + 地形递减率",
  pixel_regression: "逐格点线性回归",
  plain: "普通残差 CNN",
  cons: "+ 守恒投影",
  cons_dtr: "+ 守恒 + 地形响应",
  cons_prior: "+ 守恒 + 解析先验",
  full: "守恒 + 先验 + 地形响应",
  ensemble: "CRPS 集合（含先验）",
  ensemble_transfer: "CRPS 集合（可迁移）",
};
