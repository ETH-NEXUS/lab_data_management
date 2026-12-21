import type { InventoryMaterialListItem } from '~/types/inventory'

// Only the fields the label is built from, so the helper also accepts a full material detail.
type MaterialLabelFields = Pick<
  InventoryMaterialListItem,
  'id' | 'product_name' | 'vendor' | 'manufacturer' | 'vendor_catalog_number' | 'manufacturer_catalog_number'
>

/**
 * Builds the text of one material in a dropdown.
 *
 * The product name alone is not enough: the same name exists several times,
 * e.g. from different vendors. So the vendor and a catalog number are added.
 * When the vendor (or its catalog number) is missing, the manufacturer's is used instead.
 *
 * Accepted data example:
 * - `{ id: 7, product_name: 'Serological pipette 5mL', vendor: { id: 2, name: 'Sarstedt', label: 'Sarstedt' }, vendor_catalog_number: '102667', manufacturer: null, manufacturer_catalog_number: null }`
 *
 * Returned data examples:
 * - `'Serological pipette 5mL — Sarstedt · 102667'`
 * - `'Serological pipette 5mL — Sarstedt'` when there is no catalog number
 * - `'Serological pipette 5mL'` when nothing else is known
 * - `'Material #7'` when the material has no name
 */
export const buildInventoryMaterialOptionLabel = (material: MaterialLabelFields): string => {
  const productName = material.product_name || `Material #${material.id}`

  const companyName = material.vendor?.name || material.manufacturer?.name || ''
  const catalogNumber = material.vendor_catalog_number || material.manufacturer_catalog_number || ''

  const details: string[] = []
  if (companyName) {
    details.push(companyName)
  }
  if (catalogNumber) {
    details.push(catalogNumber)
  }

  if (details.length === 0) {
    return productName
  }

  return `${productName} — ${details.join(' · ')}`
}
