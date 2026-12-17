import type { InventoryMaterialUnitSummary } from '~/types/inventory'

/**
 * Describes a stock quantity in packages, so an opened package is visible at a glance.
 * Nothing is stored for this: it is calculated from the quantity and the package size.
 *
 * The package is the material's order unit that is not the base unit (e.g. carton = 10 pieces).
 *
 * Accepted data example (carton = 10):
 * - `('27.000000', { is_base_unit: true, ... }, [{ unit: { name: 'carton' }, base_units_per_unit: '10.000000', ... }])`
 *
 * Returned data examples (carton = 10):
 * - `'2 carton + 7/10'` for 27
 * - `'7/10 carton'` for 7
 * - `'2 carton'` for 20
 * - `''` when there is nothing to show: no package unit, quantity 0,
 *   a quantity that is not a whole number, or a stock entry not counted in the base unit
 */
export const buildInventoryStockPackagingLabel = (
  quantity: string,
  stockUnit: InventoryMaterialUnitSummary,
  materialUnits: InventoryMaterialUnitSummary[],
): string => {
  // The calculation below assumes the quantity is counted in base units.
  if (!stockUnit.is_base_unit) {
    return ''
  }

  const packageUnit = materialUnits.find((unit) => unit.is_order_unit && !unit.is_base_unit)
  if (!packageUnit) {
    return ''
  }

  const quantityNumber = Number(quantity)
  const packageSize = Number(packageUnit.base_units_per_unit)
  if (!Number.isInteger(quantityNumber) || !Number.isInteger(packageSize)) {
    return ''
  }

  if (quantityNumber <= 0 || packageSize <= 1) {
    return ''
  }

  const packageName = packageUnit.unit.name
  const fullPackages = Math.floor(quantityNumber / packageSize)
  const leftInOpenPackage = quantityNumber % packageSize

  if (leftInOpenPackage === 0) {
    return `${fullPackages} ${packageName}`
  }

  if (fullPackages === 0) {
    return `${leftInOpenPackage}/${packageSize} ${packageName}`
  }

  return `${fullPackages} ${packageName} + ${leftInOpenPackage}/${packageSize}`
}
