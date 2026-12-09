import type { InventoryMaterialDetail, InventoryMaterialUnitSummary, InventoryStockListItem } from '~/types/inventory'

/** Example: `{ id: 7, label: 'carton' }` */
export type InventoryStockUnitOption = {
  id: number
  label: string
}

const getUnitLabel = (unit: InventoryMaterialUnitSummary): string => {
  return unit.display_name || unit.unit?.label || unit.unit?.name || `Unit #${unit.id}`
}

/**
 * Lists the units a quantity of this stock entry can be entered in
 * ("Record Usage" and "Adjust stock" both offer this list).
 *
 * These are all units of the material. While the material is still loading
 * (or has no units), the stock unit alone is offered.
 *
 * Example: `[{ id: 5, label: 'piece' }, { id: 6, label: 'box' }, { id: 7, label: 'carton' }]`
 */
export const buildInventoryStockUnitOptions = (
  stock: InventoryStockListItem | null,
  materialDetail: InventoryMaterialDetail | null,
): InventoryStockUnitOption[] => {
  const materialUnits = materialDetail?.units ?? []
  if (materialUnits.length > 0) {
    return materialUnits.map((unit) => ({ id: unit.id, label: getUnitLabel(unit) }))
  }

  if (!stock) return []

  return [{ id: stock.stock_unit.id, label: getUnitLabel(stock.stock_unit) }]
}
